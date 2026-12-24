function [source_offset, hd_rate, knots, gaps] = hd_sample_map(segment, edf_duration_sec, timing)
%HD_SAMPLE_MAP Convert clinical EDF elapsed seconds to local HD samples.
% For an affine clock, read zero-based position source_offset + hd_rate * t.
% For local rate changes, KNOTS contains [EDF second, HD sample position]
% at all slope changes, restart edges and endpoints. Interpolate only
% outside GAPS, the [start,end) clinical outages in local EDF seconds.
% The fitted trigger clock maps HD seconds x to EDF seconds c + (1+d)*x.
% Read HD at trigger time t + delay(t). Invert the trigger clock once.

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
knots = [];
gaps = zeros(0,2);
if nargin < 3, return, end
z = zeros(0,3);
if isfield(timing,'zones') && ~isempty(timing.zones)
    z = timing.zones;
    assert(isnumeric(z) && isreal(z) && ismatrix(z) && size(z,2) == 3 && ...
        all(isfinite(z),'all') && all(z(:,1) < z(:,2)) && ...
        all(z(1:end-1,2) <= z(2:end,1)) && all(1+b+z(:,3)./(z(:,2)-z(:,1)) > 0), ...
        'resample_eeg_segments:InvalidTiming', ...
        'Rate changes must be ordered, disjoint and preserve increasing source time.')
end
if isfield(timing,'restarts') && ~isempty(timing.restarts)
    r = timing.restarts;
    gaps = [r.flat_start_sec r.flat_end_sec];
    assert(all(r.gap_start_sec==gaps(:,1) & r.gap_end_sec==gaps(:,2)) && ...
        all(0<gaps(:,1) & gaps(:,1)<gaps(:,2) & gaps(:,2)<edf_duration_sec) && ...
        all(gaps(1:end-1,2)<gaps(2:end,1)) && ...
        ~any(z(:,1)<gaps(:,2)' & z(:,2)>gaps(:,1)','all'), ...
        'resample_eeg_segments:InvalidTiming', ...
        'Clinical outages must be ordered, inside the segment and separate from rate changes.')
end
source_offset = trigger_rate * (physiology_delay(timing,0) - c);
if isempty(gaps) && ~any(z(:,1) < edf_duration_sec & z(:,2) > 0)
    return
end
assert(nargout >= 3,'hd_sample_map:RequiresKnots', ...
    'Use the piecewise map for segments with local rate changes or clinical outages.')
t = physiology_knots(timing,[0 edf_duration_sec])';
% At the left edge the map still has its old intercept. At recovery
% it already has the new one. No supported samples lie in between.
t = unique([t;gaps(:)]);
pos = trigger_rate * (t + physiology_delay(timing,t) - c);
assert(all(isfinite(pos)) && all(diff(pos) > 0), ...
    'resample_eeg_segments:InvalidTiming','HD sample positions must increase.')
knots = [t pos];
end
