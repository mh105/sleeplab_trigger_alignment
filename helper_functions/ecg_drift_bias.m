function bias = ecg_drift_bias(fit,probe)
%ECG_DRIFT_BIAS Frozen validation bias for a rapid probe or the terminal fit (0).
bias = 0;
if isfield(fit,'ecg_probes')
    idx = find([fit.ecg_probes.probe]==probe);
    if ~isempty(idx), bias = fit.ecg_probes(idx).bias_sec; end
end
end
