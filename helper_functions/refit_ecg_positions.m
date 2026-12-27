function [proposal,estimates] = refit_ecg_positions(fit,windows,blocks)
%REFIT_ECG_POSITIONS Remove reproducible observation bias before clock fitting.
% Positive bias means that the ECG measurement overestimates the HD delay.
% The correction is never added to the sampling knots. All original raw
% observations remain available for verification and interruption checks.
proposal = [];
estimates = table();
if fit.reference~="ECG" || isempty(blocks) || ~isfield(fit,'ecg_position')
    return
end
q = fit.ecg_position;
w = q.windows;
% A polarity reversal can mark every block in an interval as conflicting.
% Never retry or fall back to a constant by treating this as missing data.
if any(blocks.status=="conflict")
    error('fit_physiology_alignment:ECGPositionConflict', ...
        'Scalp waveform polarity did not reproduce across position episodes.')
end
b = blocks(blocks.status=="confirmed",:);
if isempty(b), return, end
restarts = table();
thirds = zeros(0,2);
if isfield(fit,'restarts') && ~isempty(fit.restarts)
    % Only previously verified steps can be carried through the refit.
    if ~isfield(fit,'restart_checks') || height(fit.restart_checks)~=height(fit.restarts) || ...
            any(fit.restart_checks.status~="verified"), return, end
    restarts = fit.restarts;
    left = [fit.usable_sec(1);max(restarts.gap_end_sec,restarts.flat_end_sec)];
    right = [min(restarts.gap_start_sec,restarts.flat_start_sec);fit.usable_sec(2)];
    edges = left+(right-left)*(0:3)/3;
    thirds = [reshape(edges(:,1:3)',[],1) reshape(edges(:,2:4)',[],1)];
else
    b.era = ones(height(b),1);
end
% Combine per-derivation medians, so several peaks from one lead cannot
% outvote a different lead. A position must recur within the same segment.
fields = {'segment','era','code'};
keys = unique(b(:,fields));
bias = nan(height(w),1);
training = nan(height(w),10+size(thirds,1));
held = bias;
gain = nan(height(keys),1);
pairs = unique(b.pair);
evidence = nan(height(keys),numel(pairs));
for k = 1:height(keys)
    s = keys.segment(k);
    code = keys.code(k);
    era = keys.era(k);
    use = w.segment==s & w.era==era & w.code==code;
    same = b.segment==s & b.era==era;
    part = b(same & b.code==code,:);
    % Count centers within a derivation. Simultaneously available leads
    % are corroboration, never additional minutes or independent turns.
    for p = 1:numel(pairs)
        z = part(part.pair==pairs(p),:);
        if numel(unique(z.episode))>=2 && numel(unique(z.bin))>=2 && sum(z.windows)>=10
            evidence(k,p) = median(z.bias_sec);
        end
    end
    if ~any(isfinite(evidence(k,:))), continue, end
    [center,spread] = estimate(part);
    if spread>.005 || abs(center)>.025
        continue
    end
    % Recompute every training label with its test tenth withheld. Each
    % test prediction also excludes the entire episode being predicted.
    for j = 1:10
        train = part.bin~=j;
        training(use,j) = estimate(part(train,:));
    end
    gains = [];
    tested_episodes = [];
    for e = unique(w.episode(use))'
        here = use & w.episode==e;
        for j = unique(w.bin(here))'
            rows = here & w.bin==j;
            i = find(rows,1);
            other = same & b.bin~=j & b.episode~=e & ...
                (b.end_sec<w.exclude_start_sec(i) | b.start_sec>w.exclude_end_sec(i));
            pred = estimate(b(other & b.code==code,:));
            if ~isfinite(pred), continue, end
            held(rows) = pred;
            training(rows,j) = pred;
            tested = part.episode==e & part.bin==j;
            if any(tested)
                tested_episodes(end+1) = e; %#ok<AGROW>
                target = estimate(part(tested,:));
                % Compare with one constant, balancing codes so that one
                % long or frequently recurring position cannot dominate.
                base = b(other,:);
                by_code = splitapply(@median,base.bias_sec,findgroups(base.code));
                if numel(by_code)>1
                    gains(end+1) = abs(target-median(by_code))-abs(target-pred); %#ok<AGROW>
                end
            end
        end
    end
    if numel(unique(tested_episodes))<2 || nnz(use & isfinite(held))<.8*nnz(use), continue, end
    % Local restart validation holds out thirds, which can cut through a
    % recording tenth. Discard overlapping blocks and filter padding when
    % forming that fold's labels. Exclude the test episode as well.
    for j = 1:size(thirds,1)
        outside = part.end_sec<thirds(j,1)-66 | part.start_sec>=thirds(j,2)+66;
        training(use,10+j) = estimate(part(outside,:));
        test = use & w.time_sec>=thirds(j,1) & w.time_sec<thirds(j,2);
        for e = unique(w.episode(test))'
            rows = test & w.episode==e;
            i = find(rows,1);
            other = outside & part.episode~=e & ...
                (part.end_sec<w.exclude_start_sec(i) | part.start_sec>w.exclude_end_sec(i));
            training(rows,10+j) = estimate(part(other,:));
        end
    end
    bias(use) = center;
    if ~isempty(gains), gain(k) = median(gains); end
end
valid = isfinite(bias) & isfinite(held) & all(isfinite(training),2);
if ~any(valid) || nnz(valid)<.8*height(w), return, end
% An independently reproducible bias is worth correcting even when its
% variation across positions is small. Keep the gain over one constant
% as a diagnostic. A switch of scalp leads must not create a bias change.
supported = ismember(keys,w(valid,fields),'rows');
for group = unique([keys.segment(supported) keys.era(supported)],'rows')'
    rows = supported & keys.segment==group(1) & keys.era==group(2);
    if ~any(all(isfinite(evidence(rows,:)),1)), return, end
end
if any(abs(held(valid)-bias(valid))>.005)
    error('fit_physiology_alignment:ECGPositionConflict', ...
        'ECG position bias did not reproduce across episodes.')
end
% No changing/unknown position is used to learn a slope. It still has to
% pass the raw measurement checks after resampling.
rows = find(windows.pair=="ECG" & windows.status=="accepted");
assert(isequal(w.time_sec,windows.time_sec(rows)) && isequal(w.segment,windows.segment(rows)), ...
    'refit_ecg_positions:GridMismatch','Expected original ECG measurements.')
work = windows;
work.status(rows(~valid)) = "unsupported position";
work.delay_sec(rows(valid)) = w.delay_sec(valid)-bias(valid);
work.ecg_fold_change = zeros(height(work),size(training,2));
work.ecg_fold_change(rows(valid),:) = bias(valid)-training(valid,:);
refit = fit_physiology_alignment(work,fit.usable_sec(2),[],fit.usable_sec,fit.zones,restarts);
if refit.reference~="ECG"
    error('fit_physiology_alignment:ECGPositionRefit','Corrected ECG failed recording-wide validation.')
end
% Keep the detector and delivery metadata attached to the frozen ramps.
proposal = fit;
for field = string(fieldnames(refit))'
    proposal.(field) = refit.(field);
end
delta = physiology_delay(proposal,fit.usable_sec)-physiology_delay(fit,fit.usable_sec);
if any(abs(delta)>.025)
    error('fit_physiology_alignment:ECGPositionRefit','Position refit exceeds the 25 ms correction margin.')
end
if isfield(fit,'boundary_errors_sec') && ~isempty(fit.boundary_errors_sec)
    t = fit.boundary_times_sec;
    proposal.boundary_errors_sec = fit.boundary_errors_sec+physiology_delay(proposal,t)-physiology_delay(fit,t);
    if isfield(q,'edges')
        for j = 1:numel(q.edges)
            a = q.edges(j);
            if isempty(a.probe), continue, end
            use = valid & w.segment==a.segment & w.era==a.era & w.code==a.code;
            if ~any(use), continue, end
            q.edges(j).bias_sec = median(bias(use));
            % Each fast probe contributes two consecutive boundary errors.
            idx = 2*j-1:2*j;
            proposal.boundary_errors_sec(idx) = proposal.boundary_errors_sec(idx)+q.edges(j).bias_sec;
        end
    end
    if any(abs(proposal.boundary_errors_sec)>.015)
        error('fit_physiology_alignment:LocalDisagreement','Position refit failed the 15 ms drift boundary check.')
    end
end
if ~isempty(proposal.zones), check_ordinary_trends(work,proposal), end
q.drift_difference_sec = q.drift_difference_sec - ...
    (proposal.drift_sec_per_sec-fit.drift_sec_per_sec)*diff(fit.usable_sec);
q.refit = true;
q.active = true;
q.original_offset_sec = fit.offset_sec;
q.original_drift = fit.drift_sec_per_sec;
w.expected_sec(valid) = bias(valid);
w.withheld_bias_sec = held;
w.residual_sec = w.delay_sec-physiology_delay(proposal,w.time_sec);
w.scored_holdout_sec = nan(height(w),1);
w.scored_holdout_sec(valid) = proposal.ecg_holdout.error_sec;
w.raw_holdout_sec = w.scored_holdout_sec+held;
q.scored_p95_sec = p95(w.scored_holdout_sec(valid));
q.raw_p95_sec = p95(w.raw_holdout_sec(valid));
q.windows = w;
proposal.ecg_position = q;
for k = find(supported)'
    use = valid & w.segment==keys.segment(k) & w.era==keys.era(k) & w.code==keys.code(k);
    if ~any(use), continue, end
    score = p95(w.scored_holdout_sec(use));
    if score>.015
        error('fit_physiology_alignment:ECGPositionRefit','Held-out ECG error exceeds 15 ms in position %g.',keys.code(k))
    end
    row = keys(k,:);
    row.bias_ms = 1000*median(bias(use));
    row.held_gain_ms = 1000*gain(k);
    row.windows = nnz(use);
    row.p95_ms = 1000*score;
    estimates = [estimates;row]; %#ok<AGROW>
end
proposal.ecg_position.estimates = estimates;
if ~isempty(restarts)
    proposal.restart_checks = verify_edf_restarts(windows,proposal);
end
end

function [center,spread] = estimate(b)
center = NaN;
spread = NaN;
if isempty(b), return, end
x = splitapply(@median,b.bias_sec,findgroups(b.pair));
center = median(x);
spread = range(x);
end

function value = p95(x)
x = sort(abs(x));
value = x(ceil(.95*numel(x)));
end
