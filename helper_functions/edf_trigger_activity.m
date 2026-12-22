function [active, idle] = edf_trigger_activity(trace, Fs)
%EDF_TRIGGER_ACTIVITY Separate pulses from zero or a sustained raised idle.
% All thresholds use the calibrated TcPPG scale. Keep the original samples
% and levels for decoding, including normal validation before a level change.
trace = trace(:);
active = trace > 1;
edges = diff([false; active; false]);
first = find(edges == 1);
last = find(edges == -1) - 1;
spans = find(last-first+1 >= 2*Fs);
levels = nan(size(spans));
for k = 1:numel(spans)
    i = spans(k);
    samples = trace(first(i):last(i));
    % A pulse is about 50 ms. Require a quiet floor with excursions above
    % it. Never treat a stuck task code or an isolated low code as idle.
    if max(samples) < 18
        continue
    end
    level = median(samples);
    if level+1 < 18 && mean(abs(samples-level) <= 1) >= 0.90
        active(first(i):last(i)) = samples > level+1;
        levels(k) = level;
    end
end
keep = isfinite(levels);
idle = table(first(spans(keep)),last(spans(keep)),levels(keep), ...
    'VariableNames',{'first_sample','last_sample','level'});
end
