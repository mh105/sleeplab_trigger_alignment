function candidate = is_leading_edf_candidate(edf_input)
%IS_LEADING_EDF_CANDIDATE Screen an early ending EDF stream before matching.
%   Use the same screen for Auto and named channels. A plausible stream
%   still requires independent validation and interval checks against HD.
events = edf_input.event_table;
candidate = false;
if edf_input.validation_sequence_count ~= 1 || height(events) < 20 || ...
        edf_input.rejected_after_validation_count ~= 0
    return
end

% Require 15 minutes of clock evidence and at least as much time without
% further detections. Measure both from the task, excluding EDF start-up.
span = events.latency(end) - events.latency(1);
if span < 900 * edf_input.trigger_Fs || span > numel(edf_input.DC_trace) - events.latency(end)
    return
end
% A stuck high final plateau produces no more rising edges. Require an
% actual return to baseline after the last task pulse, through EOF.
tail = edf_input.DC_trace(events.latency(end)+edf_input.trigger_Fs:end);
at_idle = tail <= 1;
if isfield(edf_input,'idle_runs') && ~isempty(edf_input.idle_runs)
    idle = edf_input.idle_runs(end,:);
    if idle.first_sample <= events.latency(end) && idle.last_sample == numel(edf_input.DC_trace)
        at_idle = abs(tail-idle.level) <= 1;
    end
end
if any(~isfinite(tail) | ~at_idle)
    return
end

% A truncated final cycle must still follow the four-64, 46-63 schedule.
is64 = mod((0:height(events)-1)',50) < 4;
candidate = all(events.type(is64) == "64") && all(events.type(~is64) == "63");
end
