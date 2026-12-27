function [bias,code] = expected_ecg_bias(fit,w)
%EXPECTED_ECG_BIAS Look up frozen expectations for original ECG windows.
% Unsupported positions stay at zero. Never interpolate between episodes.
bias = zeros(height(w),1);
code = nan(height(w),1);
if ~isfield(fit,'ecg_position') || ~fit.ecg_position.active, return, end
x = fit.ecg_position.windows;
[found,i] = ismember([w.segment w.time_sec],[x.segment x.time_sec],'rows');
refit = isfield(fit.ecg_position,'refit') && fit.ecg_position.refit;
assert(fit.reference=="ECG" && (refit || ...
    (isfield(fit,'ecg_calibration') && fit.ecg_calibration.adjustment_ms~=0)) && ...
    all(w.pair=="ECG") && all(found) && numel(unique(i))==height(w), ...
    'expected_ecg_bias:GridMismatch','Expected the original calibrated ECG windows.')
bias = x.expected_sec(i);
code = x.code(i);
code(isnan(bias)) = NaN;
bias(isnan(bias)) = 0;
end
