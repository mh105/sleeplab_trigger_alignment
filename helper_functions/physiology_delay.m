function delay = physiology_delay(timing,t)
%PHYSIOLOGY_DELAY Evaluate the clinical correction in seconds on the EDF clock.
% Each [start end delta] adds a continuous ramp. The full signed increment
% persists after its end, including in all later trigger segments.
delay = timing.offset_sec + timing.drift_sec_per_sec*t;
if isfield(timing,'zones')
    for i = 1:size(timing.zones,1)
        z = timing.zones(i,:);
        delay = delay + z(3)*min(1,max(0,(t-z(1))/(z(2)-z(1))));
    end
end
% A restart separates existing trigger segments. The first pulse after
% the gap selects the new intercept. No transition is fitted in the gap.
if isfield(timing,'restarts')
    r = timing.restarts;
    for i = 1:height(r)
        delay = delay + r.shift_sec(i)*(t>=r.gap_end_sec(i));
    end
end
end
