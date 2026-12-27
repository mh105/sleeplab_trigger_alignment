function fit = score_ecg_drift(fit,w,refit)
%SCORE_ECG_DRIFT Attach a frozen ECG expectation to each stable local fit.
% Use recording-time labels, never exact matching of individual QRS times.
% Common minus local delay has the opposite sign to ECG minus scalp.
if ~isfield(fit,'ecg_probes') || isempty(fit.ecg_probes), return, end
for j = 1:numel(fit.ecg_probes)
    a = fit.ecg_probes(j);
    use = w.segment==a.segment & w.era==a.era & w.code==a.code & isfinite(w.expected_sec);
    if ~refit
        % Held-out predictions vary by episode. Only use estimates for
        % this episode whose training exclusion covers the entire probe.
        use = use & w.time_sec>=a.interval_sec(1) & w.time_sec<a.interval_sec(2) & ...
            w.exclude_start_sec<=a.interval_sec(1) & w.exclude_end_sec>=a.interval_sec(2);
    end
    predicted = w.expected_sec(use);
    if isempty(predicted) || range(predicted)>.005 || any(abs(predicted)>.025), continue, end
    bias = median(predicted);
    fit.boundary_errors_sec(a.knots) = fit.boundary_errors_sec(a.knots)+bias-a.bias_sec;
    fit.ecg_probes(j).bias_sec = bias;
end
end
