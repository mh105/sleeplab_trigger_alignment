function [source_offset, hd_rate] = hd_sample_map(segment, edf_duration_sec, timing)
%HD_SAMPLE_MAP Convert clinical EDF elapsed seconds to local HD samples.
% At EDF time t, read zero-based position source_offset + hd_rate * t.
% The fitted trigger clock maps HD seconds x to EDF seconds c + (1+d)*x.
% A residual physiological delay a + b*t means we want the HD source at
% trigger time t + a + b*t. Invert the trigger clock exactly once.

span = double(segment.eeg_end_sample - segment.eeg_start_sample);
fields = ismember({'trigger_intercept_sec','trigger_drift_sec_per_sec'}, ...
    segment.Properties.VariableNames);
if any(fields)
    assert(all(fields) && ismember('eeg_duration_sec',segment.Properties.VariableNames), ...
        'hd_sample_map:IncompleteFit', 'Incomplete trigger fit for this segment.')
    c = segment.trigger_intercept_sec;
    d = segment.trigger_drift_sec_per_sec;
    duration = segment.eeg_duration_sec;
    assert(isfinite(c) && isfinite(d) && d > -1 && isfinite(duration) && duration > 0, ...
        'hd_sample_map:InvalidFit', 'The fitted trigger clock must be finite and increasing.')
    trigger_rate = (span / duration) / (1+d);
else
    % Older segment tables supplied directly to helpers have only endpoints.
    c = 0;
    trigger_rate = span / edf_duration_sec;
end

if nargin < 3
    a = 0;
    b = 0;
else
    a = timing.offset_sec;
    b = timing.drift_sec_per_sec;
    assert(isnumeric(a) && isreal(a) && isscalar(a) && isfinite(a) && ...
        isnumeric(b) && isreal(b) && isscalar(b) && isfinite(b) && b > -1, ...
        'resample_eeg_segments:InvalidTiming', ...
        'Physiological timing must define a finite, increasing map.')
end
source_offset = trigger_rate * (double(a) - c);
hd_rate = trigger_rate * (1 + double(b));
end
