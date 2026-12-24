function [t,spans] = fit_times(timing,interval)
%FIT_TIMES Return plot knots and uninterrupted spans in the supplied clock.
% Preserve slope changes but never draw a ramp through a restart. Between
% trigger segments the actual clinical flatline can have different edges.
spans = interval;
if isfield(timing,'restarts') && ~isempty(timing.restarts)
    r = timing.restarts;
    left = max(interval(1),[interval(1); r.gap_end_sec]);
    right = min(interval(2),[r.gap_start_sec; interval(2)]);
    keep = left<right;
    spans = [left(keep) right(keep)];
end
t = [];
for i = 1:size(spans,1)
    if i>1, t(end+1) = NaN; end %#ok<AGROW>
    t = [t physiology_knots(timing,spans(i,:))]; %#ok<AGROW>
end
end
