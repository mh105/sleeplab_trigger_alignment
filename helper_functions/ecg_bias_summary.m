function row = ecg_bias_summary(fit,delivery)
%ECG_BIAS_SUMMARY Compare the same ECG windows against a fixed scalp clock.
% Predictions are held out before resampling and frozen at delivery.
% Unlabelled or unsupported windows contribute their full raw residual.
validation = isfield(fit,'secondary_ecg');
if validation
    q = fit.secondary_ecg;
else
    q = fit.ecg_diagnostic;
end
method = q.method;
if nargin==1
    stage = "original";
    w = q.windows;
    residual = [w.residual_sec w.error_sec];
    bias = w.expected_sec;
    bias(isnan(bias)) = 0;
    paired = [w.difference_sec w.difference_sec-bias];
else
    stage = "delivered";
    w = delivery;
    w = w(w.interior & w.confirmed,:);
    residual = [w.delivered_sec w.delivered_error_sec];
    paired = [w.paired_raw_sec w.paired_error_sec];
end
windows = height(w);
predicted = nnz(isfinite(w.expected_sec));
shared = nnz(isfinite(paired(:,1)));
p95 = [NaN NaN];
if windows
    errors = sort(1000*abs(residual),1);
    p95 = errors(ceil(.95*windows),:);
end
paired_median = median(1000*abs(paired),1,'omitnan');
% The original models are fixed. Delivery measures residuals only.
maximum = [NaN NaN];
drift = [NaN NaN];
if nargin==1
    selected = [find(fit.pair_names==fit.reference) find(fit.pair_names=="ECG")];
    model = fit.pair_models_sec(selected,:);
    if isfield(fit,'restarts') && ~isempty(fit.restarts)
        model = [model fit.pair_restart_shifts_sec(selected,:)];
    end
    if ~isempty(q.model_sec)
        model(3,:) = [q.model_sec q.shifts_sec(:)'];
    end
    profiles = physiology_model_profiles(fit,model);
    cols = 1:size(model,1)-1;
    maximum(cols) = 1000*max(abs(profiles(2:end,:)-profiles(1,:)),[],2);
    drift(cols) = 1000*(model(2:end,2)-model(1,2));
end
row = table(stage,method,validation,windows,predicted,shared);
row.raw_p95_ms = p95(1);
row.scored_p95_ms = p95(2);
row.raw_paired_median_abs_ms = paired_median(1);
row.scored_paired_median_abs_ms = paired_median(2);
row.raw_max_difference_ms = maximum(1);
row.scored_max_difference_ms = maximum(2);
row.raw_drift_difference_ms = drift(1);
row.scored_drift_difference_ms = drift(2);
end
