function [checks, failure] = detect_physiology_interruptions(windows, segment, eeg_input, usable_sec)
%DETECT_PHYSIOLOGY_INTERRUPTIONS Check local delay changes before fitting drift.
% Inputs cover USABLE_SEC. Times of local comparisons are accepted window
% centers in seconds from the first segment trigger. The checked bracket
% cannot identify the exact break time. Compare each pair separately so
% changing the available modality cannot create a jump.
% Return failures for the caller to raise after saving diagnostic evidence.
% No change to sample indices or elapsed time is made here.

limits.step = 0.015;        % seconds, as in fit_physiology_alignment
limits.local = 30*60;       % maximum span on either side, in seconds
limits.gap = 30*60;         % maximum unsupported center gap for coverage checks
limits.edge = 10*60;        % maximum unsupported leading or trailing edge
limits.search = 3;          % consecutive minutes at a lag search boundary
failure = [];
accepted = windows.status == "accepted" & isfinite(windows.delay_sec);
checks = empty_checks(0);
for pair = unique(windows.pair(accepted))'
    part = sortrows(windows(accepted & windows.pair == pair,:),'time_sec');
    checks = [checks; compare_flanks(part,limits)]; %#ok<AGROW>
end
leading = ismember('trigger_mode',segment.Properties.VariableNames) && segment.trigger_mode == "leading";
excluded = windows.time_sec(windows.pair == "ECG" & windows.status == "polarity mismatch");
if leading
    % Beyond the last paired trigger, disappearance of *all* timing evidence
    % can also mean a jump larger than the +/-2 s lag search.
    checks = [checks; check_coverage(windows,accepted,usable_sec,limits)];
    % Continuous matching splits at known disconnects. A single projected
    % segment cannot safely carry an unsolved amplifier interruption.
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
elseif ~isempty(excluded)
    % Continuous triggers still anchor the clock. Guard only unsupported
    % gaps spanning discarded ECG evidence. Either EOG can cover the gap.
    gaps = check_coverage(windows,accepted,usable_sec,limits);
    gaps = gaps(gaps.status == "coverage gap",:);
    for k = 1:height(gaps)
        if any(excluded > gaps.before_sec(k) & excluded < gaps.after_sec(k))
            checks = [checks; gaps(k,:)]; %#ok<AGROW>
        end
    end
end

for k = find(checks.is_failure & checks.status ~= "amplifier marker")'
    % A mixed minute may still yield a peak. Allow half a window plus
    % the lag search radius, clipped to this segment.
    checks.amplifier_status(k) = amplifier_status(segment,eeg_input, ...
        [checks.before_sec(k),checks.after_sec(k)],32);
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

function rows = compare_flanks(part,limits)
t = part.time_sec;
y = part.delay_sec;
rows = empty_checks(max(0,numel(t)-5));
score = inf(height(rows),1);
for k = 3:numel(t)-3
    r = k-2;
    rows.pair(r) = part.pair(k);
    rows.before_sec(r) = t(k);
    rows.after_sec(r) = t(k+1);
    rows.gap_sec(r) = t(k+1)-t(k);
    n = min([10,k,numel(t)-k]);
    while n >= 3 && (t(k)-t(k-n+1) > limits.local || t(k+n)-t(k+1) > limits.local)
        n = n-1;
    end
    if n < 3
        rows.status(r) = "sparse";
        continue
    end
    rows.n_per_side(r) = min(n,8);
    [step,slope] = local_step(t,y,k,min(n,8));
    rows.step_sec(r) = step;
    if abs(step) <= limits.step + 10*eps
        continue
    end
    % Check persistence across different flank lengths. A single extreme
    % lag should not dictate the offset on either side. Across an unobserved
    % interval even a small slope error can resemble an abrupt change.
    short = local_step(t,y,k,min(n,5));
    long = local_step(t,y,k,n);
    if sign(step)*short > limits.step/2 && sign(step)*long > limits.step/2 && ...
            abs(short-long) <= limits.step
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
    cuts = [0; find(diff(candidates)>1 | diff(sign(rows.step_sec(candidates)))~=0); numel(candidates)];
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
end

function [step,slope] = local_step(t,y,k,n)
% The common Theil-Sen slope uses only differences on the same side.
% Including cross-gap differences would bias the slope towards the step.
[i,j] = find(triu(true(n),1));
i = [i+k-n; i+k];
j = [j+k-n; j+k];
slope = median((y(j)-y(i))./(t(j)-t(i)));
idx = (k-n+1):(k+n);
z = y(idx)-slope*(t(idx)-t(k));
step = median(z(n+1:end))-median(z(1:n));
end

function rows = check_coverage(windows,accepted,usable_sec,limits)
% A reliable window from any modality supports that time. The final fit
% still requires one pair with adequate coverage across the whole range.
t = unique(windows.time_sec(accepted));
edges = [usable_sec(1); t; usable_sec(2)];
gap = diff(edges);
threshold = repmat(limits.gap,size(gap));
threshold([1 end]) = limits.edge;
idx = find(gap > threshold);
first = edges(idx);
last = edges(idx+1);
missing = setdiff(windows.time_sec(windows.status == "search limit"),t);
if ~isempty(missing)
    edge = [0; find(diff(missing)>60); numel(missing)];
    runs = find(diff(edge)>=limits.search);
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
end
