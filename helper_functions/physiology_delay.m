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
end
