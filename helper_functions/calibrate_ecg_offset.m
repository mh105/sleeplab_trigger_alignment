function fit = calibrate_ecg_offset(fit,windows)
%CALIBRATE_ECG_OFFSET Test a single signed adjustment to an approved ECG fit.
% Pool delays are residual HD advances on the original clock. Use only the
% selected scale of each comparison. Other scales reuse the same samples.
if fit.reference~="ECG" || fit.review_required || ~isfield(fit,'pool') || ...
        isempty(fit.pool.support)
    return
end
assert(~isfield(fit,'ecg_calibration'),'calibrate_ecg_offset:AlreadyEvaluated', ...
    'The original ECG clock can only be calibrated once.')
c = struct('original_ms',1000*fit.offset_sec,'source',"",'blocks',0, ...
    'first_ms',NaN,'last_ms',NaN,'first_gain_ms',NaN,'last_gain_ms',NaN, ...
    'candidate_ms',NaN,'adjustment_ms',0,'reason',"Insufficient separate blocks");
b = fit.pool.blocks(fit.pool.blocks.selected,:);
% A single whole-night peak can corroborate timing but cannot establish
% that the bias is constant. Exclude blocks spanning the validation split.
mid = mean(fit.usable_sec);
[pairs,priority] = physiology_pairs();
for pair = pairs(priority)
    if ~ismember(pair,fit.pool.support), continue, end
    w = b(b.pair==pair,:);
    early = w.delay_ms(w.end_sec<mid);
    late = w.delay_ms(w.start_sec>=mid);
    t = (w.start_sec+w.end_sec)/2;
    quarter = min(4,1+floor(4*(t-fit.usable_sec(1))/diff(fit.usable_sec)));
    if min(numel(early),numel(late))<3 || numel(unique(quarter))<4, continue, end
    c.source = pair;
    c.blocks = height(w);
    c.first_ms = median(early);
    c.last_ms = median(late);
    c.first_gain_ms = median(abs(early))-median(abs(early-c.last_ms));
    c.last_gain_ms = median(abs(late))-median(abs(late-c.first_ms));
    c.candidate_ms = median(w.delay_ms);
    % Do not switch to another comparison if the preferred one has
    % distributed evidence of a changing discrepancy.
    quarters = accumarray(quarter,w.delay_ms,[4 1],@median);
    if abs(c.candidate_ms)<2
        c.reason = "Below 2 ms";
    elseif range(quarters)>5 || any(sign(quarters)~=sign(c.candidate_ms)) || ...
            mean(sign(w.delay_ms)==sign(c.candidate_ms))<0.8
        c.reason = "Changing discrepancy across the recording";
    elseif min(c.first_gain_ms,c.last_gain_ms)<1
        c.reason = "Insufficient improvement in withheld halves";
    else
        [c.reason,fit] = check_adjustment(c.candidate_ms,b,fit,windows,pair);
        if c.reason==""
            c.adjustment_ms = c.candidate_ms;
            c.reason = "Applied";
            fit.offset_sec = fit.offset_sec+c.adjustment_ms/1000;
            if isfield(fit,'boundary_errors_sec')
                fit.boundary_errors_sec = fit.boundary_errors_sec+c.adjustment_ms/1000;
            end
        end
    end
    break
end
fit.ecg_calibration = c;
end

function [reason,fit] = check_adjustment(delta,b,fit,windows,source)
reason = "";
% Every selected waveform must favor the adjustment, including each
% clinical era's independently pooled outer thirds. Retain the 15 ms gate.
for pair = fit.pool.support
    w = b(b.pair==pair,:);
    ends = [w.first_third_ms w.last_third_ms];
    peaks = [w.early_ms w.delay_ms w.late_ms];
    if any(abs(ends-delta)>=abs(ends),'all') || any(abs(ends-delta)>5,'all') || ...
            any(abs(peaks-delta)>15,'all')
        reason = "Inconsistent pooled evidence from " + pair;
        return
    end
    for era = unique(w.era).'
        delays = w.delay_ms(w.era==era);
        if median(abs(delays-delta))>=median(abs(delays))
            reason = "No improvement for " + pair + " in clinical interval " + era;
            return
        end
    end
end
% Do not worsen an agreeing ordinary comparison or promote a failed one.
for pair = [fit.support fit.partial_support]
    if pair=="ECG", continue, end
    w = windows(windows.pair==pair & windows.status=="accepted",:);
    y = 1000*(w.delay_sec-physiology_delay(fit,w.time_sec));
    if median(abs(y-delta))>median(abs(y))
        reason = "Ordinary evidence favors ECG over adjustment for " + pair;
        return
    end
end
% Bound shifted holdout errors without fitting any ECG fold again.
ecg = fit.pair_names=="ECG";
bound = fit.held_out_p95_sec(ecg);
knots = physiology_knots(fit,fit.usable_sec);
if isfield(fit,'local_holdout_p95_sec')
    bound = max([bound fit.local_holdout_p95_sec(ecg,:)]);
end
if isfield(fit,'restarts') && ~isempty(fit.restarts)
    knots = [knots(:);fit.restarts.gap_start_sec;fit.restarts.gap_end_sec];
end
if ~isfinite(bound) || bound>0.015
    reason = "Insufficient ECG holdout margin";
elseif any(abs(physiology_delay(fit,knots)+delta/1000)>physiology_search_seconds()-0.050)
    reason = "Insufficient search margin";
else
    knots_fail = isfield(fit,'boundary_errors_sec') && any(abs(fit.boundary_errors_sec+delta/1000)>.015);
    if bound+abs(delta)/1000>.015
        reason = "Insufficient ECG holdout margin";
    end
    if fails_local_median(fit,delta/1000)
        reason = "Insufficient local ECG median margin";
    end
    if knots_fail, reason = "Insufficient drift boundary margin"; end
    if reason~="" && isfield(fit,'ecg_position') && ~isfield(fit,'local_holdout_p95_sec')
        fit.ecg_position = validate_ecg_bias(fit,b(b.pair==source,:),delta/1000);
        if fit.ecg_position.active
            trial = score_ecg_drift(fit,fit.ecg_position.windows,false);
            if fails_local_median(trial,delta/1000) || ...
                    (isfield(trial,'boundary_errors_sec') && any(abs(trial.boundary_errors_sec+delta/1000)>.015))
                fit.ecg_position.active = false;
                return
            end
            fit = trial;
            reason = "";
        end
    end
end
end

function failed = fails_local_median(fit,delta)
failed = isfield(fit,'ecg_probes') && isfield(fit.ecg_probes,'raw_median_sec') && ...
    any(arrayfun(@(p) any(abs(p.raw_median_sec-delta-p.bias_sec)>.010),fit.ecg_probes));
end
