function [checks, failure] = detect_physiology_interruptions(windows, segment, eeg_input, usable_sec, timing)
%DETECT_PHYSIOLOGY_INTERRUPTIONS Check the transition to projected trigger time and its tail.
% WINDOWS contains the original accepted and rejected lags. TIMING is the
% recording-wide correction expressed from this segment's first trigger.
% A bracket between window centers cannot locate the exact break time.
% Return failures for the caller to raise after saving diagnostic evidence.
% No change to sample indices or elapsed time is made here.

checks = empty_checks(0);
failure = [];
if segment.trigger_mode == "continuous"
    % The trigger matcher checks intervals, markers and re-locks here.
    % Recording-wide residual checks still apply to observed intervals.
    return
end
assert(segment.trigger_mode == "leading" && ...
    ismember('last_pair_sec',segment.Properties.VariableNames) && ...
    segment.last_pair_sec >= usable_sec(1) && segment.last_pair_sec < usable_sec(2), ...
    'detect_physiology_interruptions:InvalidProjection', ...
    'Leading alignment requires the last observed pair and the projected interval.')
last_pair = segment.last_pair_sec;
limits.step = 0.050;        % provisional minimum material step, seconds
limits.drift = 0.010/diff(usable_sec); % block-deletion stability allowance per second
limits.local = 30*60;       % maximum span on either side, in seconds
limits.gap = 30*60;         % maximum unsupported center gap for coverage checks
limits.edge = 10*60;        % maximum unsupported edge of projection
limits.window_sec = physiology_window_seconds(segment);
limits.search = 3*60/limits.window_sec; % three consecutive minutes at a lag search boundary
accepted = windows.status == "accepted" & isfinite(windows.delay_sec);
for pair = unique(windows.pair(accepted))'
    part = sortrows(windows(accepted & windows.pair == pair,:),'time_sec');
    residual = part.delay_sec - (timing.offset_sec + timing.drift_sec_per_sec*part.time_sec);
    checks = [checks; compare_flanks(part,residual,last_pair,limits)]; %#ok<AGROW>
end
% Require a comparable pair on both sides of the last observed trigger.
% Alternating modalities cannot by themselves establish continuity here.
bridge = checks.before_sec <= last_pair & checks.after_sec > last_pair & ...
    checks.n_per_side >= 3 & checks.gap_sec <= limits.gap;
coverage = check_coverage(windows,accepted,[last_pair usable_sec(2)],limits);
if ~any(bridge) && ~any(coverage.before_sec == last_pair)
    row = empty_checks(1);
    row.pair = "all";
    row.before_sec = last_pair;
    row.after_sec = min(last_pair+limits.edge,usable_sec(2));
    row.gap_sec = row.after_sec-row.before_sec;
    row.status = "unverified transition";
    row.is_failure = true;
    coverage = [row; coverage];
end
checks = [checks; coverage];
% Leading alignment has no re-lock mechanism. A recorded interruption
% anywhere in this segment blocks export even inside a short signal gap.
if ~any(checks.is_failure)
    [marker,span] = amplifier_status(segment,eeg_input,usable_sec,0);
    if ~isempty(span)
        row = empty_checks(1);
        row.pair = "HD-EEG";
        row.before_sec = span(1);
        row.after_sec = span(2);
        row.gap_sec = diff(span);
        row.status = "amplifier marker";
        row.is_failure = true;
        row.amplifier_status = marker;
        row.marker_suggests = "HD-EEG";
        row.suspected_system = "HD-EEG";
        checks = [checks; row];
    end
end

for k = find(checks.is_failure & checks.status ~= "amplifier marker")'
    % A mixed window may still yield a peak. Allow half a window plus
    % the lag search radius, clipped to this segment.
    checks.amplifier_status(k) = amplifier_status(segment,eeg_input, ...
        [checks.before_sec(k),checks.after_sec(k)],limits.window_sec/2 + physiology_search_seconds());
    checks.suspected_system(k) = "uncertain";
    if checks.status(k) == "jump"
        % Record the marker-based hypothesis and the independent prediction
        % from the signed step, even if they contradict each other.
        if checks.amplifier_status(k) == "paired"
            checks.marker_suggests(k) = "HD-EEG";
        elseif checks.amplifier_status(k) == "absent"
            checks.marker_suggests(k) = "EDF";
        end
        if checks.step_sec(k) < 0
            checks.sign_suggests(k) = "HD-EEG";
        else
            checks.sign_suggests(k) = "EDF";
        end
        if checks.marker_suggests(k) == checks.sign_suggests(k)
            checks.suspected_system(k) = checks.marker_suggests(k);
        end
        % Simultaneous contradictory signs cannot identify one device.
        overlap = checks.status == "jump" & checks.before_sec < checks.after_sec(k) & ...
            checks.after_sec > checks.before_sec(k);
        if any(sign(checks.step_sec(overlap)) ~= sign(checks.step_sec(k)))
            checks.suspected_system(k) = "uncertain";
        end
    end
end
k = find(checks.status == "jump",1);
if ~isempty(k)
    failure = MException('detect_physiology_interruptions:TimingJump', ...
        ['Segment %d %s delay changed by %+.1f ms between %.1f and %.1f s. ' ...
         'Sign suggests %s time loss. HD 9001/9002 markers %s. ' ...
         'Suspected system %s. Review before alignment.'], ...
        segment.segment_index,checks.pair(k),1000*checks.step_sec(k), ...
        checks.before_sec(k),checks.after_sec(k),checks.sign_suggests(k), ...
        checks.amplifier_status(k),checks.suspected_system(k));
elseif any(checks.is_failure)
    k = find(checks.is_failure,1);
    failure = MException('detect_physiology_interruptions:UnresolvedTiming', ...
        ['Segment %d %s timing unresolved between %.1f and %.1f s (%s). ' ...
         'HD 9001/9002 markers %s. Review before alignment.'], ...
        segment.segment_index,checks.pair(k),checks.before_sec(k), ...
        checks.after_sec(k),checks.status(k),checks.amplifier_status(k));
end
end

function rows = compare_flanks(part,y,last_pair,limits)
t = part.time_sec;
% Include two preceding splits when locating a candidate. Otherwise a
% change entirely inside the measured interval can leak into the first
% projected bracket through the three-window medians below.
first = find(t > last_pair,1);
if isempty(first)
    rows = empty_checks(0);
    return
end
splits = max(3,first-3):numel(t)-3;
rows = empty_checks(numel(splits));
score = inf(height(rows),1);
for r = 1:numel(splits)
    k = splits(r);
    rows.pair(r) = part.pair(k);
    rows.before_sec(r) = t(k);
    rows.after_sec(r) = t(k+1);
    rows.gap_sec(r) = t(k+1)-t(k);
    n = min([8,k,numel(t)-k]);
    while n >= 3 && (t(k)-t(k-n+1) > limits.local || t(k+n)-t(k+1) > limits.local)
        n = n-1;
    end
    if n < 3
        rows.status(r) = "sparse";
        continue
    end
    % Check the residual contrast directly under the recording-wide fit.
    % A second model allows a level change and a shared residual slope.
    % Its slope alone would cancel any previously applied global drift.
    direct = median(y(k+1:k+3))-median(y(k-2:k));
    [step,slope,gain] = local_step(t,y,k,n);
    threshold = limits.step + limits.drift*rows.gap_sec(r);
    rows.n_per_side(r) = n;
    rows.step_sec(r) = step;
    rows.residual_change_sec(r) = direct;
    rows.loss_reduction_sec(r) = gain;
    rows.threshold_sec(r) = threshold;
    if abs(direct) <= threshold
        continue
    end
    % Reserve device attribution for a persistent change improving the
    % median absolute error by at least half the minimum step's ideal gain.
    if n > 3 && sign(direct)*step > threshold && gain > threshold/4
        rows.status(r) = "jump";
    else
        rows.status(r) = "unresolved";
    end
    score(r) = abs((y(k+1)-y(k))-slope*rows.gap_sec(r)-step);
end
% Neighboring splits can contain the same persistent step. Choose the
% bracket whose adjacent measured change best matches the flank estimate.
% Keep neighboring estimates for inspection, without assigning duplicate
% device hypotheses to the same candidate.
candidates = find(isfinite(score));
if ~isempty(candidates)
    cuts = [0; find(diff(candidates)>1 | diff(sign(rows.residual_change_sec(candidates)))~=0); numel(candidates)];
    for i = 1:numel(cuts)-1
        group = candidates(cuts(i)+1:cuts(i+1));
        supported = group(rows.status(group) == "jump");
        if isempty(supported)
            supported = group;
        end
        [~,best] = min(score(supported));
        chosen = supported(best);
        rows.is_failure(chosen) = true;
        rows.status(group(group~=chosen)) = "neighbor";
    end
end
rows = rows(rows.after_sec > last_pair,:);
end

function [step,slope,gain] = local_step(t,y,k,n)
% The common Theil-Sen slope uses only differences on the same side.
% Including cross-gap differences would bias the slope towards the step.
[i,j] = find(triu(true(n),1));
i = [i+k-n; i+k];
j = [j+k-n; j+k];
slope = median((y(j)-y(i))./(t(j)-t(i)));
idx = (k-n+1):(k+n);
z = y(idx)-slope*(t(idx)-t(k));
left = median(z(1:n));
right = median(z(n+1:end));
step = right-left;
% Permit a pair-specific constant bias under either hypothesis.
single_error = median(abs(y(idx)-median(y(idx))));
step_error = median(abs([z(1:n)-left; z(n+1:end)-right]));
gain = single_error-step_error;
end

function rows = check_coverage(windows,accepted,projection,limits)
% A reliable window from any modality supports that time. The global fit
% already requires one pair with adequate coverage across the whole range.
observed = unique(windows.time_sec(accepted));
t = observed(observed > projection(1));
edges = [projection(1); t; projection(2)];
gap = diff(edges);
threshold = repmat(limits.gap,size(gap));
threshold([1 end]) = limits.edge;
idx = find(gap > threshold);
if isempty(t)
    idx = 1;
end
first = edges(idx);
last = edges(idx+1);
% Include a run already underway when paired triggers ended.
missing = setdiff(windows.time_sec(windows.status == "search limit"),observed);
if ~isempty(missing)
    edge = [0; find(diff(missing)>limits.window_sec); numel(missing)];
    runs = find(diff(edge)>=limits.search & missing(edge(2:end)) > projection(1));
    first = [first; missing(edge(runs)+1)];
    last = [last; missing(edge(runs+1))];
end
rows = empty_checks(numel(first));
rows.pair(:) = "all";
rows.before_sec = first;
rows.after_sec = last;
rows.gap_sec = last-first;
rows.status(:) = "coverage gap";
rows.status(numel(idx)+1:end) = "search loss";
rows.is_failure(:) = true;
end

function [status,span] = amplifier_status(segment,eeg_input,interval,padding)
status = "unavailable";
span = [];
if ~isfield(eeg_input,'amplifier_interruptions')
    return
end
events = eeg_input.amplifier_interruptions;
status = "absent";
if isempty(events)
    return
end
[offset,rate] = hd_sample_map(segment,segment.edf_duration_sec);
origin = segment.eeg_start_sample+offset;
lo = max(origin+rate*(interval(1)-padding),segment.eeg_start_sample);
hi = min(origin+rate*(interval(2)+padding),segment.eeg_end_sample);
% At a segment edge include the original anchor regardless of sub-sample
% differences between the linear trigger fit and its first or last pulse.
if interval(1) == 0
    lo = segment.eeg_start_sample;
end
if interval(2) == segment.edf_duration_sec
    hi = segment.eeg_end_sample;
end
last = events.reconnect_latency;
last(isnan(last)) = Inf;
near = events.disconnect_latency <= hi & last >= lo;
if ~any(near)
    return
end
span = ([max(lo,min(events.disconnect_latency(near))),min(hi,max(last(near)))]-origin)/rate;
if nnz(near) == 1
    status = string(events.pairing_status(near));
elseif nnz(near) > 1
    status = "multiple";
end
end

function rows = empty_checks(n)
number = nan(n,1);
label = strings(n,1);
rows = table(label,number,number,number,number,number,repmat("ok",n,1), ...
    label,label,label,label,false(n,1),'VariableNames', ...
    {'pair','before_sec','after_sec','gap_sec','n_per_side','step_sec', ...
    'status','amplifier_status','marker_suggests','sign_suggests','suspected_system','is_failure'});
rows.residual_change_sec = number;
rows.loss_reduction_sec = number;
rows.threshold_sec = number;
end
