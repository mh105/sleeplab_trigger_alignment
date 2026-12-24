function probe = refine_drift_zone(candidate,interval,polarity,segment,eeg,edf, ...
    header,signal_headers,signals,overrides)
%REFINE_DRIFT_ZONE Remeasure one neighborhood on this segment's EDF clock.
% All observations stay local until the selected knots enter the pooled fit.
% Two window lengths are sensitivity checks on the same data, never pooled.
limits = [max(interval(1),candidate.center_sec-480), ...
          min(interval(2),candidate.center_sec+480)];
probe.candidate = candidate;
probe.interval_sec = limits;
probe.regular_width_sec = physiology_window_seconds(segment);
probe.polarity = polarity;
for width = [10 20]
    w = measure_physiology_lags(segment,eeg,edf,header,signal_headers,signals, ...
        overrides,[],limits,width);
    % A short probe cannot establish or change the segment-wide ECG sign.
    if polarity==0
        w.status(w.pair=="ECG" & w.status=="accepted") = "undecided polarity";
    end
    probe.("windows"+width) = filter_ecg_polarity(w,polarity);
end
% Use a fixed lag throughout. An EOG-based candidate may have no usable
% contemporaneous ECG, or the same latencies but a different channel bias.
w = probe.windows20;
ecg = w.pair=="ECG" & w.status=="accepted";
lag = candidate.lag_sec;
if nnz(ecg)>=4
    lag = median(w.delay_sec(ecg));
end
[probe.beats,shapes] = measure_qrs_delays(segment,eeg,edf,header,signal_headers, ...
    signals,overrides,[],limits,lag,polarity);
probe = select_drift_evidence(probe);
probe.context = drift_position_context(probe,segment,edf,header,signal_headers,signals,shapes);
end
