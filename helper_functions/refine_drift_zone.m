function probe = refine_drift_zone(candidate,interval,polarity,segment,eeg,edf, ...
    header,signal_headers,signals,overrides,eog_polarity)
%REFINE_DRIFT_ZONE Remeasure one neighborhood on this segment's EDF clock.
% All observations stay local until the selected knots enter the pooled fit.
% Two window lengths are sensitivity checks on the same data, never pooled.
limits = [max(interval(1),candidate.center_sec-480), ...
          min(interval(2),candidate.center_sec+480)];
boundary = ismember('edge',candidate.Properties.VariableNames);
if boundary
    % Pin the boundary exactly to the trigger, even at fractional times.
    probe.edge = candidate.edge;
    if probe.edge=="start", limits(1) = interval(1); else, limits(2) = interval(2); end
    candidate.lag_sec = NaN;
end
probe.candidate = candidate;
probe.interval_sec = limits;
probe.regular_width_sec = physiology_window_seconds(segment);
probe.polarity = polarity;
for width = [10 20]
    w = measure_physiology_lags(segment,eeg,edf,header,signal_headers,signals, ...
        overrides,[],limits,width);
    % A short probe cannot establish or change the segment-wide signs.
    if nargin>=11, w = filter_eog_polarity(w,eog_polarity); end
    if polarity==0
        w.status(w.pair=="ECG" & w.status=="accepted") = "undecided polarity";
    end
    probe.("windows"+width) = filter_ecg_polarity(w,polarity);
end
% A mastoid or EOG candidate may have a different fixed delay from ECG.
% Center the QRS search on local ECG when possible and hold it fixed.
w = probe.windows20;
ecg = w.pair=="ECG" & w.status=="accepted";
lag = candidate.lag_sec;
if nnz(ecg)>=4
    lag = median(w.delay_sec(ecg));
end
[probe.beats,shapes] = measure_qrs_delays(segment,eeg,edf,header,signal_headers, ...
    signals,overrides,[],limits,lag,polarity);
probe = select_drift_evidence(probe);
if isempty(probe), return, end
probe.context = drift_position_context(probe,segment,edf,header,signal_headers,signals,shapes);
end
