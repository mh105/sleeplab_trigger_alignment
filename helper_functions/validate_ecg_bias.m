function q = validate_ecg_bias(fit,blocks,delta)
%VALIDATE_ECG_BIAS Test a proposed *constant* calibration on held-out ECG.
% Bias estimates are differences of residuals on the same frozen clock.
% Neither the proposed adjustment nor a delivered waveform trains a bias.
q = fit.ecg_position;
w = q.windows;
if ~isfield(fit,'ecg_holdout') || ~isfield(fit,'trigger_mode') || ...
        fit.trigger_mode~="continuous" || isempty(q.summary) || ...
        (isfield(fit,'restarts') && ~isempty(fit.restarts)) || ...
        ~isequal(w.time_sec,fit.ecg_holdout.time_sec) || ...
        any(~isfinite(fit.ecg_holdout.error_sec)) || ...
        ~isfinite(q.drift_difference_sec) || abs(q.drift_difference_sec)>.010
    return
end
% Freeze membership from coverage alone. Outcomes can reject the whole
% validation, never switch particular test observations back to zero.
reproducible = true;
for k = 1:height(q.summary)
    s = q.summary(k,:);
    use = w.segment==s.segment & w.era==s.era & w.code==s.code & isfinite(w.predicted_sec);
    if nnz(use)<10, continue, end
    episodes = w.episode(use);
    if nnz(accumarray(findgroups(episodes),1)>=5)<2, continue, end
    for j = find(use)'
        % The pooled block spans contributing centers. Omit the whole
        % episode, its padding and the test tenth even for long blocks.
        edges = fit.usable_sec(1)+[w.bin(j)-1 w.bin(j)]*diff(fit.usable_sec)/10;
        train = (blocks.end_sec<w.exclude_start_sec(j) | blocks.start_sec>w.exclude_end_sec(j)) & ...
            (blocks.end_sec<edges(1) | blocks.start_sec>=edges(2));
        if nnz(train)<3, continue, end
        w.expected_sec(j) = w.predicted_sec(j)-median(blocks.delay_ms(train))/1000;
    end
    supported = use & isfinite(w.expected_sec);
    if ~any(supported), continue, end
    if nnz(accumarray(findgroups(w.episode(supported)),1)>=5)<2
        w.expected_sec(use) = NaN;
        continue
    end
    r = w.residual_sec(supported);
    gain = median(abs(r))-median(abs(r-w.predicted_sec(supported)));
    reproducible = reproducible && gain>=.001;
end
% Score EVERY original fold observation, including unknown, changing and
% unsupported positions. Their expected residual stays zero.
known = isfinite(w.expected_sec);
expected = w.expected_sec;
expected(~known) = 0;
w.raw_holdout_sec = fit.ecg_holdout.error_sec-delta;
w.scored_holdout_sec = w.raw_holdout_sec-expected;
q.windows = w;
q.raw_p95_sec = p95(w.raw_holdout_sec);
q.scored_p95_sec = p95(w.scored_holdout_sec);
if ~reproducible || nnz(known)<.8*height(w) || numel(unique(w.code(known)))<2 || ...
        q.scored_p95_sec>.015 || q.scored_p95_sec>=q.raw_p95_sec
    return
end
% A dominant position must not conceal bad predictions for a rarer code.
for code = unique(w.code(known))'
    keep = known & w.code==code;
    if p95(w.scored_holdout_sec(keep))>.015
        return
    end
end
q.active = true;
end

function value = p95(x)
ordered = sort(abs(x));
value = ordered(ceil(.95*numel(ordered)));
end
