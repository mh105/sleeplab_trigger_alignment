function [delivery,confirmed,failure] = verify_physiology_alignment( ...
    before, after, timing, duration_sec, segment_i, usable_sec)
%VERIFY_PHYSIOLOGY_ALIGNMENT Check delivered samples on the fitted EDF clock.
% Pair the same windows with the same peak polarity. Edge guards have
% already been applied within each segment. No additional model is fitted.
% Pass [] as segment_i for pooled verification. Request three outputs to
% save diagnostic evidence before throwing a failed accuracy check.

if nargin < 6
    usable_sec = [0 duration_sec];
end
assert(isnumeric(usable_sec) && isreal(usable_sec) && isequal(size(usable_sec),[1 2]) && ...
    0 <= usable_sec(1) && usable_sec(1) < usable_sec(2) && usable_sec(2) <= duration_sec, ...
    'verify_physiology_alignment:InvalidRange', ...
    'Verification requires increasing usable limits within the duration.')
usable_sec = double(usable_sec);
assert(~isfield(timing,'usable_sec') || isequal(timing.usable_sec,usable_sec), ...
    'verify_physiology_alignment:RangeMismatch', ...
    'Verify the same interval used for fitting.')
assert(isequal(before.pair,after.pair) && isequal(before.time_sec,after.time_sec) && ...
    isequal(ismember('segment',before.Properties.VariableNames),ismember('segment',after.Properties.VariableNames)) && ...
    (~ismember('segment',before.Properties.VariableNames) || isequal(before.segment,after.segment)), ...
    'verify_physiology_alignment:WindowMismatch', ...
    'Original and delivered measurements must use the same segments and windows.')
assert(all(before.time_sec >= usable_sec(1) & before.time_sec <= usable_sec(2)), ...
    'verify_physiology_alignment:WindowOutsideRange', ...
    'Verification includes a window outside the usable interval.')

label = 'Recording';
if ~isempty(segment_i)
    label = sprintf('Segment %d',segment_i);
end
failure = [];
reference = timing.reference;
confirmed = after;
matching = before.status == "accepted" & sign(before.peak_r) == sign(after.peak_r);
confirmed.status(after.status == "accepted" & ~matching) = "unconfirmed";
candidates = before.pair == reference & before.status == "accepted" & after.status ~= "edge";
matched = candidates & confirmed.status == "accepted";
t = after.time_sec(matched)-usable_sec(1);
usable_duration = diff(usable_sec);
n = nnz(matched);
residual = after.delay_sec(matched);
p95 = NaN;
raw_p95 = NaN;
position = isfield(timing,'ecg_position') && timing.ecg_position.active;
if position
    [expected,code] = expected_ecg_bias(timing,before(candidates,:));
    retained = matched(candidates);
end
if n > 0
    errors = sort(abs(residual));
    raw_p95 = errors(ceil(0.95*n));
    if position
        errors = sort(abs(residual-expected(retained)));
    end
    p95 = errors(ceil(0.95*n));
end
delivery = struct('reference',reference,'tested',nnz(candidates),'matched',n, ...
    'median_sec',median(residual),'p95_abs_sec',raw_p95,'validation_p95_sec',p95);
fprintf(['  %s delivered %s: %d/%d interior measurements confirmed. Median ' ...
    'delay %+.2f ms, absolute p95 %.2f ms.\n'],label,reference,n,nnz(candidates), ...
    1000*delivery.median_sec,1000*raw_p95)
if position
    fprintf('  Delivered ECG p95 against frozen position predictions %.2f ms (limit 15 ms).\n',1000*p95)
end
if n < max(10,0.8*nnz(candidates)) || min(t) > usable_duration*0.2 || ...
        max(t) < usable_duration*0.8
    failure = MException('verify_physiology_alignment:InsufficientEvidence', ...
        ['%s failed the %s check after resampling. %d/%d interior measurements ' ...
         'confirmed. Require 80%%, at least 10 windows and coverage near both ends.'], ...
        label,reference,n,nnz(candidates));
elseif ~isfinite(p95) || p95 > 0.015
    failure = MException('verify_physiology_alignment:ResidualDelay', ...
        '%s delivered %s absolute prediction error p95 exceeds 15 ms.',label,reference);
elseif position
    % A short position episode could disappear or slip while the full
    % recording still passes. Keep the original interior denominator.
    group = code;
    if isfield(timing.ecg_position,'refit') && timing.ecg_position.refit
        % Test the same segment, clinical interval and position that
        % supplied each bias. A long stay cannot mask a lost shorter one.
        era = ones(size(code));
        if isfield(timing,'restarts') && ~isempty(timing.restarts)
            era = 1+sum(before.time_sec(candidates)>=timing.restarts.gap_end_sec',2);
        end
        group = findgroups(before.segment(candidates),era,code);
    end
    for id = unique(group(isfinite(group)))'
        use = group==id;
        err = sort(abs(residual(use(retained))-expected(use & retained)));
        if numel(err)<.8*nnz(use) || err(ceil(.95*numel(err)))>.015
            failure = MException('verify_physiology_alignment:ECGPosition', ...
                'Position %g lost ECG coverage or exceeds 15 ms prediction error.',code(find(use,1)));
            break
        end
    end
end
if isfield(timing,'secondary_ecg')
    [delivery.secondary_ecg,shared] = score_secondary(timing.secondary_ecg.windows,timing.reference,before,confirmed);
    issue = verify_secondary(delivery.secondary_ecg,shared);
    if isempty(failure), failure = issue; end
elseif isfield(timing,'ecg_diagnostic')
    % Score the same frozen predictions, without changing any raw test.
    delivery.ecg_diagnostic = score_secondary(timing.ecg_diagnostic.windows,timing.reference,before,confirmed);
end
if isfield(timing,'corroboration')
    comparisons = confirmed;
    if position && isfield(timing.ecg_position,'refit') && timing.ecg_position.refit
        % Compare the same bias-corrected observations that informed the
        % refit. Keep raw delivered delays for all reproduction checks.
        rows = comparisons.pair=="ECG" & comparisons.status=="accepted";
        [bias,state] = expected_ecg_bias(timing,comparisons(rows,:));
        comparisons.delay_sec(rows) = comparisons.delay_sec(rows)-bias;
        idx = find(rows);
        comparisons.status(idx(isnan(state))) = "unsupported position";
    end
    [report,issue] = corroborate_physiology(comparisons,timing,true);
    if isempty(failure), failure = issue; end
    % Verify the *same* supporting methods. A new peak or a different
    % method after resampling cannot substitute for lost corroboration.
    original = timing.corroboration;
    report.tested = zeros(height(report),1);
    report.confirmed = zeros(height(report),1);
    report.reproduction_p95_ms = nan(height(report),1);
    for i = 1:height(report)
        use = before.pair==report.pair(i) & before.status=="accepted" & after.status~="edge";
        ok = use & confirmed.status=="accepted";
        report.tested(i) = nnz(use);
        report.confirmed(i) = nnz(ok);
        % A genuine, modest lead bias should still be present after applying
        % the common clock. Test the change relative to the expected residual.
        expected = before.delay_sec(ok)-physiology_delay(timing,before.time_sec(ok));
        err = sort(abs(confirmed.delay_sec(ok)-expected));
        if ~isempty(err)
            report.reproduction_p95_ms(i) = 1000*err(ceil(0.95*numel(err)));
        end
        % A calibrated ECG used for partial support still owes the full
        % reproduction and endpoint checks of its independent raw fit.
        full = original.role(i)=="agreeing fit" || ...
            (report.position_corrected(i) && timing.pair_status(i)=="eligible");
        if ~isempty(failure) || ~full
            continue
        end
        times = (before.time_sec(ok)-usable_sec(1))/usable_duration;
        if numel(err)<max(10,0.8*nnz(use)) || min(times)>0.2 || max(times)<0.8 || ...
                ~isfinite(report.reproduction_p95_ms(i)) || report.reproduction_p95_ms(i)>15
            failure = MException('verify_physiology_alignment:LostCorroboration', ...
                'The delivered %s comparison does not reproduce its original evidence.',report.pair(i));
        end
    end
    if isempty(failure) && isscalar(timing.support) && ~isempty(timing.partial_support) && ...
            ~any(ismember(report.pair,timing.partial_support) & report.role=="partial support")
        failure = MException('verify_physiology_alignment:LostCorroboration', ...
            'Original partial corroboration did not survive resampling.');
    end
    delivery.corroboration = report;
end
if ~isempty(failure) && nargout < 3
    throw(failure)
end
end

function [score,shared] = score_secondary(score,reference,before,confirmed)
% No new position estimates or peak selection on the delivered signal.
rows = before.pair=="ECG" & before.status=="accepted";
ecg = confirmed(rows,:);
assert(isequal(score.time_sec,ecg.time_sec) && isequal(score.segment,ecg.segment) && ...
    height(unique(score(:,{'segment','time_sec'})))==height(score), ...
    'verify_physiology_alignment:WindowMismatch','Secondary ECG prediction grid changed.')
bias = score.expected_sec;
bias(isnan(bias)) = 0;
score.interior = ecg.status~="edge";
score.confirmed = ecg.status=="accepted" & isfinite(ecg.delay_sec);
score.delivered_sec = ecg.delay_sec;
score.delivered_error_sec = ecg.delay_sec-bias;
score.reproduction_sec = ecg.delay_sec-score.residual_sec;
base = confirmed(confirmed.pair==reference & confirmed.status=="accepted",:);
[found,idx] = ismember([ecg.segment ecg.time_sec],[base.segment base.time_sec],'rows');
score.paired_raw_sec = nan(height(ecg),1);
score.paired_error_sec = nan(height(ecg),1);
shared = found & score.confirmed & isfinite(score.difference_sec);
score.paired_raw_sec(shared) = score.delivered_sec(shared)-base.delay_sec(idx(shared));
score.paired_error_sec(shared) = score.delivered_error_sec(shared)-base.delay_sec(idx(shared));
end

function issue = verify_secondary(score,shared)
% These extra gates apply only when the original validation needed bias.
issue = [];
code = score.code;
code(isnan(score.expected_sec)) = NaN;
% A constant pools paired evidence across positions within an interval.
% Keep checking ECG itself even in positions with no direct scalp pairs.
if ismember('validation_group',score.Properties.VariableNames)
    native = findgroups(score.segment,score.era,code);
    for k = unique(native(score.calibration=="constant"))'
        use = score.interior & native==k;
        ok = use & score.confirmed;
        if nnz(ok)<.8*nnz(use) || exceeds(score.delivered_error_sec(ok)) || exceeds(score.reproduction_sec(ok))
            issue = MException('verify_physiology_alignment:ECGPosition', ...
                'A fixed ECG bias failed to reproduce in one body position after resampling.');
            return
        end
    end
    code = score.validation_group;
end
group = findgroups(score.segment,score.era,code);
for k = [0;unique(group(isfinite(group)))]'
    use = score.interior & (k==0 | group==k);
    ok = use & score.confirmed;
    paired = use & isfinite(score.difference_sec);
    if ~any(ok) || nnz(ok)<.8*nnz(use) || nnz(ok & shared)<.8*nnz(paired) || ...
            (k==0 && nnz(ok)<10) || ...
            exceeds(score.delivered_error_sec(ok)) || exceeds(score.reproduction_sec(ok)) || ...
            exceeds(score.paired_error_sec(use & shared))
        issue = MException('verify_physiology_alignment:ECGPosition', ...
            'Secondary ECG lost coverage or failed a frozen 15 ms position check after resampling.');
        return
    end
end
end

function yes = exceeds(x)
x = sort(abs(x));
yes = isempty(x) || any(~isfinite(x)) || x(ceil(.95*numel(x)))>.015;
end
