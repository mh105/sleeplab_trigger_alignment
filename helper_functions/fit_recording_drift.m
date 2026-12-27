function [fit,probes,issue,restart_checks] = fit_recording_drift(windows,clock,probes,trigger_mode,terminal)
%FIT_RECORDING_DRIFT Reconcile measured changes with one ordinary EDF drift.
% Each probe belongs to one segment. Boundaries are local to that segment.
% The recording fit uses only the original, evenly spaced measurements.
% Request ISSUE to save the failed retention diagnostics before stopping.
zones = zeros(0,3);
restart_checks = table();
selected = [];
for k = 1:numel(probes)
    p = probes{k};
    s = p.candidate.segment;
    if p.status=="review" && ~(nargin>=4 && trigger_mode=="continuous" && ...
            isfield(p,'allow_retention') && p.allow_retention)
        error('fit_physiology_alignment:UnresolvedChange', ...
            'Segment %d near %.1f s requires review. %s.',s,p.candidate.center_sec,p.reason)
    elseif p.status=="accepted"
        selected(end+1) = k; %#ok<AGROW>
        zones(end+1,:) = p.fit.zone+[clock.start_sec(s) clock.start_sec(s) 0]; %#ok<AGROW>
    end
end
% Terminal pieces are already continuous and validated together. They
% have no following ordinary flank for the alternating amplitude update.
if nargin>=5 && ~isempty(terminal)
    origin = clock.start_sec(end);
    assert(trigger_mode=="continuous" && terminal.status=="accepted" && ...
        terminal.segment==numel(clock.start_sec) && ...
        origin+terminal.edges(end)==clock.duration_sec && ...
        all(zones(:,2)<=origin+terminal.edges(1)), ...
        'fit_physiology_alignment:InvalidTerminalDrift', ...
        'Terminal drift requires a distinct, supported final interval.')
    zones = [zones;terminal.zones+[origin origin 0]];
end
if isfield(clock,'restarts') && ~isempty(clock.restarts)
    r = clock.restarts;
    starts = clock.start_sec(:);
    inside = r.before_segment==r.after_segment;
    between = ~inside;
    bounds = [starts(2:end);clock.duration_sec];
    assert(nargin>=4 && trigger_mode=="continuous" && ...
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
% A slow change can accumulate over many trigger intervals without ever
% producing the short, large contrast used to launch the fast probes.
% Only search continuous recordings with no overlap with those probes.
sustained = table();
fast = 1:numel(selected);
if nargin>=4 && trigger_mode=="continuous"
    [broad,sustained] = detect_sustained_drift(windows,clock,zones);
    if ~isempty(broad)
        [zones,order] = sortrows([zones;broad],1);
        [~,fast] = ismember(fast,order);
        disp(sustained)
    end
end
fit = fit_clock(windows,clock,zones);
if ~isempty(zones)
    fit = reconcile_zones(fit,windows,clock,probes,selected,zones,fast);
end
fit.sustained = sustained;
fit.zone_probes = selected;
fit.fast_zone_indices = fast;
if nargin>=4, fit.trigger_mode = string(trigger_mode); end
if nargin>=5 && ~isempty(terminal)
    times = terminal.edges;
    difference = physiology_delay(fit,origin+times)-physiology_delay(terminal.model,times);
    fit.boundary_errors_sec = [fit.boundary_errors_sec;difference(:)];
    if max(abs(difference))>.015
        error('fit_physiology_alignment:LocalDisagreement', ...
            'Terminal drift disagrees with the common correction by more than 15 ms.')
    end
end
% Test unresolved small contrasts against the final common clock, including
% any supported changes elsewhere. Delivery is checked again in Step 6.
[probes,issue] = verify_retained_drift(probes,windows,fit);
if isempty(issue) && isfield(fit,'restarts')
    [restart_checks,issue] = verify_edf_restarts(windows,fit);
    fit.restart_checks = restart_checks;
    disp(restart_checks,false)
end
if ~isempty(issue)
    fit = [];
    if nargout<3, throw(issue), end
end
end

function fit = fit_clock(windows,clock,zones)
% Do not introduce a free offset for an immaterial change. Refit the
% restricted model and recheck all boundaries, including zero shifts.
r = table();
if isfield(clock,'restarts'), r = clock.restarts; end
fit = fit_physiology_alignment(windows,clock.duration_sec,[],clock.usable_sec,zones,r);
if isempty(r), return, end
active = true(height(r),1);
while any(active)
    small = abs(fit.restarts.shift_sec)<=0.015;
    if ~any(small), break, end
    idx = find(active);
    active(idx(small)) = false;
    fit = fit_physiology_alignment(windows,clock.duration_sec,[],clock.usable_sec,zones,r(active,:));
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
    fit = review_physiology_fit(windows,fit);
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
for j = 1:numel(selected)
    p = probes{selected(j)};
    knots = p.fit.zone(1:2);
    predicted = p.fit.baseline(1)+p.fit.baseline(2)*knots+[0 p.fit.zone(3)];
    difference = physiology_delay(fit,zones(fast(j),1:2))-predicted;
    fit.boundary_errors_sec = [fit.boundary_errors_sec;difference(:)];
    if max(abs(difference))>0.015
        error('fit_physiology_alignment:LocalDisagreement', ...
            'Zone %d disagrees with the common correction by more than 15 ms.',j)
    end
end
w = windows(windows.status=="accepted" & windows.pair==fit.reference,:);
w.delay_sec = w.delay_sec - physiology_delay(fit,w.time_sec);
breaks = zones(:,1:2);
if isfield(fit,'restarts')
    breaks = sortrows([breaks; fit.restarts.gap_start_sec fit.restarts.gap_end_sec]);
end
starts = [clock.usable_sec(1);breaks(:,2)];
stops = [breaks(:,1);clock.usable_sec(2)];
for s = unique(w.segment)'
    for i = 1:numel(starts)
        use = w.segment==s & w.time_sec>=starts(i) & w.time_sec<=stops(i);
        t = w.time_sec(use);
        if numel(t)<10 || t(end)-t(1)<300 || max(diff(t))>diff(t([1 end]))/2
            continue
        end
        y = w.delay_sec(use);
        [a,b] = find(triu(true(numel(t),numel(t)),1));
        change = median((y(b)-y(a))./(t(b)-t(a)))*(t(end)-t(1));
        fprintf('  Segment %d, ordinary interval %.1f to %.1f min, residual trend %+.2f ms\n', ...
            s,t(1)/60,t(end)/60,1000*change)
        if abs(change)>0.015
            error('fit_physiology_alignment:ResidualTrend', ...
                'Ordinary drift is inconsistent across %.1f to %.1f s in segment %d.',t(1),t(end),s)
        end
    end
end
end
