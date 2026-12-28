function [fit,probes,issue,restart_checks,terminal,original] = fit_recording_drift( ...
    windows,clock,probes,trigger_mode,terminal,position,rescan)
%FIT_RECORDING_DRIFT Reconcile measured changes with one ordinary EDF drift.
% Each probe belongs to one segment. Boundaries are local to that segment.
% The recording fit uses only the original, evenly spaced measurements.
% Request ISSUE to save the failed retention diagnostics before stopping.
% Optional native position labels are for secondary validation only.
% RESCAN remeasures newly exposed rapid changes on the original signals.
% Never fit the recording clock to residuals or to the dense local grids.
if nargin<4, trigger_mode = ""; end
if nargin<5, terminal = []; end
if nargin<6, position = []; end
if nargin<7, rescan = []; end
continuous = trigger_mode=="continuous";
sustained = table();
extended = false;
last_scan_count = 0;
retry_error = [];
retry_review = false;
retryable = "fit_physiology_alignment:"+["PoorPrediction","UnstableTiming","AmbiguousDrift","ResidualTrend"];
original = probes;
fit = [];
restart_checks = table();
% Each repeat must add a disjoint validated change. Never silently accept
% an unfinished search, nor retry a failed clock with fewer constraints.
for pass = 1:8
    [zones,selected,fast] = collect_zones(original,terminal,sustained,clock,trigger_mode);
    if continuous
        residual = remove_increments(windows,zones);
        [added,rows] = detect_sustained_drift(residual,clock,zones,extended);
        if ~isempty(retry_error) && isempty(added), rethrow(retry_error), end
        retry_error = [];
        if retry_review
            % No new evidence leaves the original hold and any opportunity
            % for downstream waveform pooling intact.
            if isempty(added)
                fprintf('  No corroborated longer change. Retaining the original %s fit for review or pooling.\n',fit.reference)
                return
            end
            % The old fit cannot survive a failed rescan of the new zones.
            fit = [];
            restart_checks = table();
            retry_review = false;
        end
        if ~isempty(added)
            % Two apparently distinct ramps can be estimates of opposite
            % flanks of the same bend. In each uninterrupted interval,
            % accept the strongest held-out evidence first. Re-estimate
            % every other candidate after removing that increment.
            take = first_changes(rows,clock,zones);
            rows = rows(take,:);
            added = added(take,:);
            rows.search_pass = repmat(pass,height(rows),1);
            rows.extended = repmat(extended,height(rows),1);
            sustained = refine_neighbors(sustained,added,zones,windows,clock);
            sustained = sortrows([sustained;rows],'start_sec');
            fprintf('  Drift search pass %d, %d additional sustained change(s).\n',pass,height(rows))
            disp(rows)
            zones = collect_zones(original,terminal,sustained,clock,trigger_mode);
        end
        if ~isempty(rescan) && size(zones,1)>last_scan_count
            last_scan_count = size(zones,1);
            before = numel(original);
            had_terminal = ~isempty(terminal);
            [original,terminal,issue] = rescan(original,terminal,zones);
            if isempty(issue) && (numel(original)>before || (~had_terminal && ~isempty(terminal)))
                try
                    [zones,selected,fast] = collect_zones(original,terminal,sustained,clock,trigger_mode);
                catch exception
                    % Preserve a failed second-pass probe for the Step 4 plots.
                    if ~strcmp(exception.identifier,'fit_physiology_alignment:UnresolvedChange')
                        rethrow(exception)
                    end
                    issue = exception;
                end
            end
            if ~isempty(issue)
                probes = original;
                if nargout<3, throw(issue), end
                return
            end
            if size(zones,1)>last_scan_count, continue, end
        end
        if ~isempty(added), continue, end
    end
    try
        [fit,probes,issue,restart_checks] = fit_current(windows,clock,original,trigger_mode, ...
            terminal,position,zones,selected,fast,sustained);
    catch exception
        if ~continuous || extended || ~ismember(string(exception.identifier),retryable)
            rethrow(exception)
        end
        % The usual preliminary slope screen can pass even though a
        % held-out block fails. Broaden the search before any export.
        fprintf('  Recording drift validation failed (%s). Searching longer residual changes.\n',exception.message)
        extended = true;
        retry_error = exception;
        continue
    end
    if nargout<3 && ~isempty(issue), throw(issue), end
    % A single eligible fit can mask a timing failure in the other
    % comparisons. Coverage and polarity alone cannot open this retry.
    if continuous && ~extended && isempty(issue) && fit.review_required
        unstable = ismember(fit.pair_failure_id,retryable);
        if any(unstable)
            fprintf(['  %s lacks corroboration after timing failures in %s. ' ...
                'Searching longer residual changes.\n'],fit.reference,strjoin(fit.pair_names(unstable),', '))
            extended = true;
            retry_review = true;
            continue
        end
    end
    if extended && isempty(issue) && ~fit.review_required
        fprintf('  Recording clock passed after the extended residual drift search.\n')
    end
    return
end
error('fit_physiology_alignment:DriftIterationLimit', ...
    'Drift search did not stabilize in eight passes. Review the remaining timing changes.')
end

function previous = refine_neighbors(previous,added,zones,windows,clock)
% A newly discovered ramp may have supplied part of an older ramp's
% apparent ordinary flank. Remeasure that change within its own interval.
% Only replace the same signed change on improved held-out evidence from
% both original witnesses. Do not move a knot across a recording boundary.
for i = 1:height(previous)
    old = previous(i,:);
    if ~any(added(:,1)<old.right_sec & added(:,2)>old.left_sec), continue, end
    other = [zones(zones(:,1)~=old.start_sec,:);added];
    residual = remove_increments(windows,other);
    [~,rows] = detect_sustained_drift(residual,clock,other,old.extended);
    if isempty(rows), continue, end
    overlap = min(rows.end_sec,old.end_sec)-max(rows.start_sec,old.start_sec);
    match = rows.segment==old.segment & rows.pair==old.pair & rows.witness==old.witness & ...
        sign(rows.change_ms)==sign(old.change_ms) & rows.ramp_ms<old.ramp_ms & ...
        overlap>=0.5*max(old.end_sec-old.start_sec,rows.end_sec-rows.start_sec);
    if nnz(match)~=1, continue, end
    previous(i,rows.Properties.VariableNames) = rows(match,:);
    zones(zones(:,1)==old.start_sec,:) = [rows.start_sec(match) rows.end_sec(match) rows.change_ms(match)/1000];
    fprintf('  Refined sustained change from %.2f-%.2f to %.2f-%.2f min after isolating adjacent changes.\n', ...
        old.start_sec/60,old.end_sec/60,rows.start_sec(match)/60,rows.end_sec(match)/60)
end
end

function take = first_changes(rows,clock,zones)
cuts = zones(:,2);
if isfield(clock,'restarts') && ~isempty(clock.restarts)
    cuts = [cuts;clock.restarts.flat_end_sec];
end
group = findgroups(rows.segment,sum(rows.start_sec>=cuts',2));
ratio = rows.ramp_ms./min(rows.line_ms,rows.step_ms);
take = false(height(rows),1);
for g = unique(group)'
    idx = find(group==g);
    [~,i] = min(ratio(idx));
    take(idx(i)) = true;
end
end

function out = remove_increments(windows,zones)
out = windows;
inc = struct('offset_sec',0,'drift_sec_per_sec',0,'zones',zones);
out.delay_sec = windows.delay_sec-physiology_delay(inc,windows.time_sec);
end

function [zones,selected,fast] = collect_zones(probes,terminal,sustained,clock,trigger_mode)
zones = zeros(0,3);
selected = [];
for k = 1:numel(probes)
    p = probes{k};
    s = p.candidate.segment;
    if p.status=="review" && ~(trigger_mode=="continuous" && ...
            isfield(p,'allow_retention') && p.allow_retention)
        error('fit_physiology_alignment:UnresolvedChange', ...
            'Segment %d near %.1f s requires review. %s.',s,p.candidate.center_sec,p.reason)
    elseif p.status=="accepted"
        selected(end+1) = k; %#ok<AGROW>
        zones(end+1,:) = p.fit.zone+[clock.start_sec(s) clock.start_sec(s) 0]; %#ok<AGROW>
    end
end
% Both recording boundaries are probed before the interior. Preserve
% probe-to-zone correspondence when restoring chronological order.
if ~isempty(selected)
    [zones,order] = sortrows(zones,1);
    selected = selected(order);
end
% Terminal pieces are already continuous and validated together. They
% have no following ordinary flank for the alternating amplitude update.
if ~isempty(terminal)
    origin = clock.start_sec(end);
    assert(trigger_mode=="continuous" && terminal.status=="accepted" && ...
        terminal.segment==numel(clock.start_sec) && ...
        origin+terminal.edges(end)==clock.duration_sec && ...
        all(zones(:,2)<=origin+terminal.edges(1)), ...
        'fit_physiology_alignment:InvalidTerminalDrift', ...
        'Terminal drift requires a distinct, supported final interval.')
    zones = [zones;terminal.zones+[origin origin 0]];
end
fast = 1:numel(selected);
if ~isempty(sustained)
    added = [sustained.start_sec sustained.end_sec sustained.change_ms/1000];
    [zones,order] = sortrows([zones;added],1);
    [~,fast] = ismember(fast,order);
end
end

function [fit,probes,issue,restart_checks] = fit_current(windows,clock,probes,trigger_mode, ...
        terminal,position,zones,selected,fast,sustained)
clock.position = [];
if ~isempty(position)
    if trigger_mode=="continuous" && isfield(position,'locate')
        position.local = position.locate(probes,terminal);
        position = rmfield(position,'locate');
    end
    if isfield(clock,'restarts'), position.restarts = clock.restarts; end
    % Do not learn the expected ECG bias from any disputed neighborhood,
    % including overlapping proposals that cross an episode or bin edge.
    omit = false(height(windows),1);
    for k = 1:numel(probes)
        p = probes{k};
        if p.status~="review", continue, end
        group = p.candidate;
        if isfield(p,'contrasts'), group = p.contrasts; end
        for j = find(group.pair=="ECG")'
            s = group.segment(j);
            width = position.widths(min(s,numel(position.widths)));
            omit = omit | (windows.segment==s & abs(windows.local_sec-group.center_sec(j))<=480+width+6);
        end
    end
    position.omit = omit;
    % Leading mode may describe a bias, but must pass the raw checks.
    if trigger_mode=="continuous", clock.position = position; end
end
restart_checks = table();
if isfield(clock,'restarts') && ~isempty(clock.restarts)
    r = clock.restarts;
    starts = clock.start_sec(:);
    inside = r.before_segment==r.after_segment;
    between = ~inside;
    bounds = [starts(2:end);clock.duration_sec];
    assert(trigger_mode=="continuous" && ...
        all(inside | r.after_segment==r.before_segment+1) && ...
        all(r.before_segment>=1 & r.after_segment<=numel(starts)) && ...
        (~any(between) || (all(r.gap_end_sec(between)==starts(r.after_segment(between))) && ...
            all((windows.segment>=r.after_segment(between)')== ...
                (windows.time_sec>=r.gap_end_sec(between)'),'all'))) && ...
        (~any(inside) || all(r.gap_start_sec(inside)==r.flat_start_sec(inside) & ...
            r.gap_end_sec(inside)==r.flat_end_sec(inside) & ...
            r.gap_start_sec(inside)>starts(r.before_segment(inside)) & ...
            r.gap_end_sec(inside)<bounds(r.after_segment(inside)))), ...
        'fit_physiology_alignment:InvalidRestart', ...
        'A clinical restart must lie inside one continuous trigger segment or separate two adjacent ones.')
end
fit = fit_clock(windows,clock,zones);
if ~isempty(zones)
    fit = reconcile_zones(fit,windows,clock,probes,selected,zones,fast);
end
fit.sustained = sustained;
fit.zone_probes = selected;
fit.fast_zone_indices = fast;
if trigger_mode~="", fit.trigger_mode = string(trigger_mode); end
if ~isempty(terminal)
    origin = clock.start_sec(end);
    times = terminal.edges;
    difference = physiology_delay(fit,origin+times)-physiology_delay(terminal.model,times);
    fit.boundary_times_sec = [fit.boundary_times_sec;origin+times(:)];
    fit.boundary_errors_sec = [fit.boundary_errors_sec;difference(:)];
end
% One constant expectation per uninterrupted ECG fit. Keep every local
% slope and the original measured knot differences, including the tail.
if isfield(clock.position,'local') && ~isempty(clock.position.local)
    fit.ecg_probes = clock.position.local;
    for j = 1:numel(fit.ecg_probes)
        k = fit.ecg_probes(j).probe;
        if k==0
            % All terminal knots follow the two per rapid probe.
            idx = 2*numel(selected)+1:numel(fit.boundary_errors_sec);
        else
            i = find(selected==k);
            idx = 2*i-1:2*i;
        end
        fit.ecg_probes(j).knots = idx;
    end
    fit = check_ecg_zones(fit,windows,clock,probes,terminal);
end
if isfield(fit,'boundary_errors_sec')
    bad = find(abs(fit.boundary_errors_sec)>.015,1);
    if ~isempty(bad)
        label = "Terminal drift";
        if bad<=2*numel(selected), label = "Zone "+ceil(bad/2); end
        error('fit_physiology_alignment:LocalDisagreement', ...
            '%s disagrees with the common correction by more than 15 ms.',label)
    end
end
% Test unresolved small contrasts against the final common clock, including
% any supported changes elsewhere. Delivery is checked again in Step 6.
original = probes;
[probes,issue] = verify_retained_drift(original,windows,fit);
if ~isempty(issue) && ~isempty(clock.position) && fit.reference~="ECG" && ...
        ~isfield(fit,'secondary_ecg') && any(cellfun(@failed_ecg_peak,probes))
    q = validate_secondary_ecg(windows,fit,clock.position,false);
    if ~isempty(q)
        fit.secondary_ecg = q;
        [probes,issue] = verify_retained_drift(original,windows,fit);
    end
end
if isempty(issue) && isfield(fit,'restarts')
    [restart_checks,issue] = verify_edf_restarts(windows,fit);
    fit.restart_checks = restart_checks;
    disp(restart_checks,false)
end
if ~isempty(issue)
    fit = [];
elseif fit.reference~="ECG" && ~isempty(position) && ~isfield(fit,'secondary_ecg')
    % Only the final clock needs a diagnostic. Never attach predictions
    % to secondary_ecg here. That field changes votes and delivery gates.
    try
        q = validate_secondary_ecg(windows,fit,position,true);
        if ~isempty(q), fit.ecg_diagnostic = q; end
    catch exception
        % An optional waveform read or diagnostic fit must not trigger
        % another drift search or change the raw alignment decision.
        warning('fit_recording_drift:ECGDiagnosticUnavailable', ...
            'Could not report ECG bias (%s). %s',exception.identifier,exception.message)
    end
end
end

function yes = failed_ecg_peak(p)
yes = p.status=="review" && isfield(p,'retention') && ...
    any(arrayfun(@(q) q.pair=="ECG" && q.peak_only && q.status~="within tolerance",p.retention));
end

function fit = check_ecg_zones(fit,windows,clock,probes,terminal)
% Determine the need for a fallback from pre-delivery evidence only.
% A bias cannot resolve a coverage, polarity or signed change failure.
needed = false(size(fit.ecg_probes));
for j = 1:numel(fit.ecg_probes)
    a = fit.ecg_probes(j);
    if a.probe==0
        p = terminal;
    else
        p = probes{a.probe};
    end
    predicted = p.before;
    predicted.delay_sec = predicted.delay_sec-physiology_delay(fit, ...
        clock.start_sec(a.segment)+predicted.time_sec);
    if a.probe==0
        [summary,issue] = verify_terminal_drift(p.before,predicted,p.edges,p.width_sec,p.pair,p.witnesses);
    elseif isfield(p,'edge')
        duration = diff([clock.start_sec(:);clock.duration_sec]);
        local = segment_physiology_timing(fit,clock,[zeros(size(duration)) duration]);
        [summary,issue] = verify_boundary_drift(p,predicted,p.fit.zone,local(a.segment));
    else
        [summary,issue] = verify_drift_zone(p.before,predicted,p.fit.zone,p.width_sec);
    end
    % A later constant calibration shifts these medians by exactly -delta.
    fit.ecg_probes(j).raw_median_sec = summary.median_sec;
    needed(j) = (~isempty(issue) && endsWith(issue.identifier,':ResidualDelay')) || ...
        any(abs(fit.boundary_errors_sec(a.knots))>.015);
end
if fit.reference=="ECG" || ~any(needed), return, end
if ~isfield(fit,'secondary_ecg')
    q = validate_secondary_ecg(windows,fit,clock.position,false);
    if isempty(q), return, end
else
    q = fit.secondary_ecg;
end
fit.ecg_probes = fit.ecg_probes(needed);
fit = score_ecg_drift(fit,q.windows,false);
if any([fit.ecg_probes.bias_sec]~=0), fit.secondary_ecg = q; end
end

function fit = fit_clock(windows,clock,zones)
% Do not introduce a free offset for an immaterial change. Refit the
% restricted model and recheck all boundaries, including zero shifts.
r = table();
if isfield(clock,'restarts'), r = clock.restarts; end
active = true(height(r),1);
try
    fit = fit_physiology_alignment(windows,clock.duration_sec,[],clock.usable_sec,zones,r,clock.position);
catch exception
    % An outer interval contained in a single global holdout cannot
    % support its own intercept. Across an existing padded trigger gap
    % we can still test the more restrictive hypothesis of no change.
    edges = clock.usable_sec(1)+[.1 .9]*diff(clock.usable_sec);
    if ~strcmp(exception.identifier,'fit_physiology_alignment:RestartCoverage') || ...
            height(r)~=1 || r.after_segment~=r.before_segment+1 || ...
            ismember('coarse_sec',r.Properties.VariableNames) || ...
            ~(r.gap_start_sec<edges(1) || r.gap_end_sec>=edges(2))
        rethrow(exception)
    end
    fprintf('  One side of the trigger gap fits in one global bin. Testing continuity only.\n')
    active(:) = false;
    fit = fit_physiology_alignment(windows,clock.duration_sec,[],clock.usable_sec,zones,r(active,:),clock.position);
    fit.restart_continuity_only = true;
end
if isempty(r), return, end
while any(active)
    small = abs(fit.restarts.shift_sec)<=0.015;
    if ~any(small), break, end
    idx = find(active);
    active(idx(small)) = false;
    fit = fit_physiology_alignment(windows,clock.duration_sec,[],clock.usable_sec,zones,r(active,:),clock.position);
end
r.shift_sec = zeros(height(r),1);
shifts = zeros(numel(fit.pair_names),height(r));
if any(active)
    r.shift_sec(active) = fit.restarts.shift_sec;
    shifts(:,active) = fit.pair_restart_shifts_sec;
end
fit.restarts = r;
fit.pair_restart_shifts_sec = shifts;
if any(~active)
    % Clinical eras still delimit partial support even for zero-sized steps.
    if isfield(fit,'secondary_ecg'), fit = rmfield(fit,'secondary_ecg'); end
    fit = review_physiology_fit(windows,fit,clock.position);
end
end

function fit = reconcile_zones(fit,windows,clock,probes,selected,zones,fast)
% Hold the independently validated knots fixed. Alternate between the
% ordinary slope from the ten bins and robust changes between flanks with
% that slope removed. Dense beats estimate increments, never bin weights.
for pass = 1:5
    if isempty(selected), break, end
    previous = zones(:,3);
    for j = 1:numel(selected)
        idx = fast(j);
        p = probes{selected(j)};
        % The one-sided solver has already validated this increment.
        % There is no second ordinary flank for an amplitude update.
        if isfield(p,'edge'), continue, end
        w = p.before(p.before.status=="accepted",:);
        u = p.fit.zone(1);
        v = p.fit.zone(2);
        % A neighboring zone may also lie inside this probe. Subtract its
        % contribution using the previous pass, independent of update order.
        other = fit;
        other.zones(idx,:) = [];
        t = clock.start_sec(p.candidate.segment)+w.time_sec;
        residual = w.delay_sec-physiology_delay(other,t);
        half = p.width_sec/2;
        zones(idx,3) = median(residual(w.time_sec>v+half)) - median(residual(w.time_sec<u-half));
        if abs(zones(idx,3)-p.fit.zone(3))>0.005 || sign(zones(idx,3))~=sign(p.fit.zone(3))
            error('fit_physiology_alignment:InconsistentRate', ...
                'The common drift changes zone %d by more than 5 ms or reverses its sign.',j)
        end
    end
    fit = fit_clock(windows,clock,zones);
    if max(abs(zones(:,3)-previous))<0.0001, break, end
    if pass==5
        error('fit_physiology_alignment:UnstableZones','Zone amplitudes did not stabilize within 0.1 ms.')
    end
end
% Check the common clock against the local predictions at both boundaries.
% Also check independent stretches between changes for residual trends.
fit.boundary_errors_sec = zeros(0,1);
fit.boundary_times_sec = zeros(0,1);
for j = 1:numel(selected)
    p = probes{selected(j)};
    knots = p.fit.zone(1:2);
    predicted = p.fit.baseline(1)+p.fit.baseline(2)*knots+[0 p.fit.zone(3)];
    difference = physiology_delay(fit,zones(fast(j),1:2))-predicted;
    fit.boundary_times_sec = [fit.boundary_times_sec;zones(fast(j),1:2)'];
    fit.boundary_errors_sec = [fit.boundary_errors_sec;difference(:)];
end
check_ordinary_trends(windows,fit)
end
