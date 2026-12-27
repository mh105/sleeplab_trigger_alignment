function report = compare_ecg_refit_pool(original,pool,fs)
%COMPARE_ECG_REFIT_POOL Compare scalp residuals on two ECG sampling maps.
% ORIGINAL holds pre-refit waveform sums. POOL is the final pre-resampling
% verification. Use its exact contributors at each level on both clocks.
% These are descriptive measurements, never a vote for either clock.
report = table();
if isempty(pool.blocks), return, end
b = pool.blocks(pool.blocks.pair~="ECG",:);
if isempty(b), return, end
report = b(:,{'pair','era','level','start_sec','end_sec','windows','retained_sec','selected'});
report.before_ms = nan(height(b),1);
report.after_ms = b.delay_ms;
report.abs_gain_ms = nan(height(b),1);
report.before_status = repmat("unavailable",height(b),1);
report.after_status = b.status;
report.comparison = repmat("different grid",height(b),1);
keys = {'pair','segment','time_sec'};
w = pool.windows;
if ~isequal(original(:,keys),w(:,keys)), return, end

% For extended verification, the original 60 s pass already computed
% masked products for shorter intervals. Reuse only eligible counts on
% this diagnostic copy. A fragment below 15 s cannot supply a comparison.
if pool.extended && ismember('fragment_n',original.Properties.VariableNames)
    use = original.n==0 & original.fragment_n>=15*fs;
    original.n(use) = original.fragment_n(use);
end
for j = 1:height(b)
    % EDF times are recording-wide and disjoint across trigger segments.
    rows = find(w.pair==b.pair(j) & w.time_sec>=b.start_sec(j) & ...
        w.time_sec<=b.end_sec(j) & w.n>0);
    if numel(rows)~=b.windows(j) || ~isequal(original.n(rows),w.n(rows))
        report.comparison(j) = "different samples";
        continue
    end
    old = pooled_physiology_block(original,rows,fs);
    report.before_ms(j) = old.delay_ms;
    report.before_status(j) = old.status;
    % A replicated peak beyond 15 ms is still a measurable residual.
    % Retain such errors so that large improvements are visible.
    if ~all(ismember([old.status b.status(j)],["confirmed","conflict"]))
        report.comparison(j) = "unresolved";
    elseif sign(old.peak_r)~=sign(b.peak_r(j))
        report.comparison(j) = "polarity changed";
    else
        report.comparison(j) = "paired";
        report.abs_gain_ms(j) = abs(old.delay_ms)-abs(b.delay_ms(j));
    end
end
end
