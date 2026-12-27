function pairs = pooled_physiology_pairs(fit)
% Only missing coverage can be supplemented. Never reinstate a failed fit.
names = fit.pair_names(:);
use = fit.pair_status(:)=="insufficient coverage";
if isfield(fit,'secondary_ecg') && fit.secondary_ecg.global_check
    use(names=="ECG") = false;
end
% An ECG reference can also have a full agreeing bipolar EOG fit. Measure
% its pooled residual for optional calibration without changing its role.
if fit.reference=="ECG"
    use = use | (names=="EOG_bipolar" & fit.pair_status(:)=="eligible");
end
pairs = names(use & names~=fit.reference).';
end
