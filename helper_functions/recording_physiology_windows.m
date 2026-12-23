function [pooled,clock] = recording_physiology_windows(local,segments,trigger_Fs,intervals)
%RECORDING_PHYSIOLOGY_WINDOWS Place local windows on one elapsed EDF clock.
% Keep the first paired pulse as the origin even if its segment contributes
% no measurements. EDF trigger sample positions include time across restarts.
n = height(segments);
duration = segments.edf_duration_sec;
assert(n > 0 && numel(local)==n && isequal(size(intervals),[n 2]) && ...
    all(isfinite(intervals),'all') && all(intervals(:,1) >= 0 & ...
    intervals(:,1) < intervals(:,2) & intervals(:,2) <= duration), ...
    'recording_physiology_windows:InvalidRange', ...
    'Each matched segment needs its own nonempty usable interval.')
start = (double(segments.edf_start_sample)-double(segments.edf_start_sample(1)))/trigger_Fs;
assert(isscalar(trigger_Fs) && isfinite(trigger_Fs) && trigger_Fs > 0 && ...
    all(diff(start) >= duration(1:end-1)), ...
    'recording_physiology_windows:InvalidClock','EDF segments must be ordered and disjoint.')
clock.start_sec = start;
clock.duration_sec = start(end)+duration(end);
clock.usable_sec = [intervals(1,1) start(end)+intervals(end,2)];
for s = 1:n
    w = local{s};
    assert(all(w.time_sec >= intervals(s,1) & w.time_sec <= intervals(s,2)), ...
        'recording_physiology_windows:WindowOutsideRange', ...
        'Segment %d contains a measurement outside its usable interval.',s)
    w.segment = repmat(s,height(w),1);
    w.local_sec = w.time_sec;
    w.time_sec = start(s)+w.local_sec;
    local{s} = w;
end
pooled = vertcat(local{:});
end
