function timing = fit_physiology_alignment(windows, duration_sec, segment_i, usable_sec, zones, restarts, position)
%FIT_PHYSIOLOGY_ALIGNMENT Fit one shared drift on elapsed EDF time.
% Pass [] as segment_i for recording-wide fitting. A segment number labels
% standalone fits in diagnostics. Regional consistency is tested separately.
% USABLE_SEC defaults to [0 duration_sec]. Supply windows from the usable
% interval with times still relative to the first matched trigger.
% ZONES optionally contains [start end signed_change] in EDF seconds.
% RESTARTS contains independently detected EDF gaps. Only these boundaries
% permit a new intercept. Refit both drift and intercepts in every fold
% except when recalibrating ECG with previously verified steps held fixed.
% Pair models describe the common baseline after removing validated ramps.
% Optional POSITION labels can only explain a secondary ECG disagreement.
% Fit each pair separately. Different channel biases must never become a
% slope just because the available channels change during the night.
% Rows of pair_models_sec correspond to pair_names. Its columns are delay
% at usable_sec(1) and total change over the usable interval, in seconds.
% For modeled restarts, local_holdout_p95_sec has the same row ordering
% and a column per chronological third of each uninterrupted EDF interval.
%
% The following limits are provisional timing tolerances for this pipeline.
% Stability under block deletion is a diagnostic, not a confidence interval.
label = 'Recording';
if ~isempty(segment_i)
    label = sprintf('Segment %d',segment_i);
end
limits.min_windows = 20;
limits.min_bins = 8;            % out of 10, including both ends
limits.min_per_bin = 2;
limits.max_gap = 0.20;          % fraction of usable interval
limits.stability = 0.010;       % seconds at either endpoint or across interval
limits.negligible = 0.005;      % maximum change for an offset-only fit
limits.prediction = 0.015;      % 95th percentile held-out error, seconds
limits.max_delay = physiology_search_seconds() - 0.050; % 50 ms inside the search

[pairs,priority] = physiology_pairs();
n = numel(pairs);
good = windows.status == "accepted";
if nargin<6 || isempty(restarts), restarts = table(); end
model = nan(n,2+height(restarts));
cv95 = nan(n,1);
counts = zeros(n,1);
bin_counts = zeros(n,1);
pair_status = repmat("insufficient coverage",n,1);
pair_failure_id = strings(n,1);
bin_medians = nan(10,n);
local_errors = nan(n,3*(height(restarts)+1));
first_failure = [];
assert(isscalar(duration_sec) && isfinite(duration_sec) && duration_sec > 0, ...
    'fit_physiology_alignment:InvalidDuration', ...
    '%s has invalid duration.',label)
if nargin < 4
    usable_sec = [0 duration_sec];
end
assert(isnumeric(usable_sec) && isreal(usable_sec) && isequal(size(usable_sec),[1 2]) && ...
    0 <= usable_sec(1) && usable_sec(1) < usable_sec(2) && usable_sec(2) <= duration_sec, ...
    'fit_physiology_alignment:InvalidRange', ...
    '%s requires increasing usable limits within its duration.',label)
usable_sec = double(usable_sec);
assert(all(windows.time_sec >= usable_sec(1) & windows.time_sec <= usable_sec(2)), ...
    'fit_physiology_alignment:WindowOutsideRange', ...
    '%s includes windows outside the usable interval.',label)
usable_duration = diff(usable_sec);
if nargin < 5 || isempty(zones)
    zones = zeros(0,3);
end
assert(isnumeric(zones) && size(zones,2)==3 && all(isfinite(zones),'all') && ...
    all(zones(:,1)>=usable_sec(1) & zones(:,2)<=usable_sec(2) & zones(:,2)>zones(:,1)) && ...
    all(zones(2:end,1)>=zones(1:end-1,2)), ...
    'fit_physiology_alignment:InvalidZones','Expected disjoint zones within the usable interval.')
% Keep only the original windows in the ten bins. A dense patch of QRS
% detections must not change the weight of a minute in the baseline fit.
increments = struct('offset_sec',0,'drift_sec_per_sec',0,'zones',zones);
original = windows;
windows.delay_sec = windows.delay_sec - physiology_delay(increments,windows.time_sec);
knots = unique([usable_sec(:);zones(:,1);zones(:,2)]);
limits.cuts = zeros(1,0);
limits.fixed_steps = [];
if ~isempty(restarts)
    a = restarts.gap_start_sec;
    b = restarts.gap_end_sec;
    assert(all(a>usable_sec(1) & b<usable_sec(2) & a<b) && all(a(2:end)>b(1:end-1)) && ...
        ~any(windows.time_sec>a' & windows.time_sec<b','all') && ...
        ~any(zones(:,1)<b' & zones(:,2)>a','all'), ...
        'fit_physiology_alignment:InvalidRestart','Restart gaps must separate observed intervals.')
    knots = unique([knots;a;b]);
    limits.cuts = (b'-usable_sec(1))/usable_duration;
    if ismember('ecg_fold_change',windows.Properties.VariableNames)
        limits.fixed_steps = restarts.shift_sec(:)';
    end
    % Exclude the union of the clinical outage and any trigger gap.
    % Define thirds by elapsed time, independent of which leads survived.
    left = [usable_sec(1);max(b,restarts.flat_end_sec)];
    right = [min(a,restarts.flat_start_sec);usable_sec(2)];
    assert(all(left<right),'fit_physiology_alignment:InvalidRestart', ...
        'Each restart must have a usable EDF interval on both sides.')
    limits.thirds = (left-usable_sec(1)+(right-left)*[1 2]/3)/usable_duration;
end
limits.knots = (knots-usable_sec(1))/usable_duration;
limits.added = physiology_delay(increments,knots);
limits.design = design(limits.knots,limits.cuts);
fprintf('\nPhysiology timing for %s (usable %.2f to %.2f of %.2f minutes)\n', ...
    label,usable_sec(1)/60,usable_sec(2)/60,duration_sec/60)
for p = 1:numel(pairs)
    subset = windows(good & windows.pair == pairs(p),:);
    counts(p) = height(subset);
    t = (subset.time_sec-usable_sec(1))/usable_duration;
    y = subset.delay_sec;
    bin = min(10,1+floor(10*t));
    [covered,populated] = has_coverage(t,bin,limits);
    bin_counts(p) = numel(populated);
    fprintf('  %s: %d windows, %d/10 time bins',pairs(p),counts(p),numel(populated))
    if ~covered
        fprintf(' (insufficient coverage)\n')
        continue
    end
    try
        % ECG polarity is chosen within each trigger segment. A consistent
        % change of sign across a restart need not change the peak delay.
        polarity = sign(subset.peak_r);
        if pairs(p) == "ECG" && ismember('segment',subset.Properties.VariableNames)
            consistency = sum(abs(accumarray(subset.segment,polarity)))/height(subset);
        else
            consistency = abs(mean(polarity));
        end
        assert(consistency >= 0.8,'fit_physiology_alignment:UnstablePolarity', ...
            '%s has inconsistent %s peak polarity.',label,pairs(p))
        changes = [];
        if pairs(p)=="ECG" && ismember('ecg_fold_change',subset.Properties.VariableNames)
            changes = subset.ecg_fold_change;
        elseif pairs(p)=="ECG" && ismember('ecg_validation_change',subset.Properties.VariableNames)
            % A secondary ECG diagnostic must estimate restart shifts
            % independently to detect disagreement with the scalp clock.
            changes = subset.ecg_validation_change;
        end
        [model(p,:),cv95(p),bin_medians(:,p),local_errors(p,:),errors] = ...
            validate_fit(t,y,bin,limits,label,pairs(p),changes);
        if pairs(p)=="ECG"
            % Preserve the signed out-of-fold errors on their original grid.
            % A later constant calibration scores these same ECG folds.
            ecg_holdout = table(subset.time_sec,errors,'VariableNames',{'time_sec','error_sec'});
        end
    catch exception
        if ~startsWith(exception.identifier,'fit_physiology_alignment:')
            rethrow(exception)
        end
        if isempty(first_failure)
            first_failure = exception;
        end
        pair_status(p) = string(exception.message);
        pair_failure_id(p) = string(exception.identifier);
        fprintf(' (rejected comparison)\n')
        warning(exception.identifier,'%s',exception.message)
        continue
    end
    pair_status(p) = "eligible";
    fprintf(', offset at usable start %+.2f ms, change %+.2f ms, held-out p95 %.2f ms\n', ...
        1000*model(p,1),1000*model(p,2),1000*cv95(p))
end

% Evaluate every measure independently before applying the priority order.
eligible = find(isfinite(model(:,1)));
if isempty(eligible)
    if ~isempty(first_failure)
        throw(first_failure)
    end
    error('fit_physiology_alignment:InsufficientCoverage', ...
        ['%s lacks well-distributed physiological evidence. ' ...
         'Accepted windows: EOG-M2 %d, bipolar EOG %d, ECG %d, Mastoid %d. ' ...
         'Require at least %d windows and both ends of the usable interval.'], ...
        label,counts(1),counts(2),counts(3),counts(4),limits.min_windows)
end
primary = priority(find(ismember(priority,eligible),1));
line = model(primary,:);
% The resampler uses seconds from the first trigger, including when the
% fitted interval starts later. Keep that clock for residual checks too.
drift = line(2)/usable_duration;
offset = line(1) - drift*usable_sec(1);
timing = struct('offset_sec',offset,'drift_sec_per_sec',drift,'usable_sec',usable_sec, ...
    'reference',pairs(primary),'support',pairs(eligible), ...
    'pair_names',pairs,'populated_bins',bin_counts, ...
    'accepted_counts',counts,'pair_status',pair_status,'pair_failure_id',pair_failure_id, ...
    'held_out_p95_sec',cv95,'pair_models_sec',model(:,1:2));
timing.zones = zones;
if timing.reference=="ECG"
    timing.ecg_holdout = ecg_holdout;
end
if ~isempty(restarts)
    restarts.shift_sec = line(3:end)';
    timing.restarts = restarts;
    timing.pair_restart_shifts_sec = model(:,3:end);
    timing.local_holdout_p95_sec = local_errors;
    fprintf('  %s worst held-out local third p95 %.2f ms across %d EDF intervals.\n', ...
        timing.reference,1000*max(local_errors(primary,:)),height(restarts)+1)
end
if nargin<7, position = []; end
timing = review_physiology_fit(original,timing,position);
% A whole-segment holdout provides an independent diagnostic where the
% remaining reference windows can still support a recording-wide fit.
timing.bin_holdout_sec = bin_medians(:,primary);
if ismember('segment',windows.Properties.VariableNames)
    w = windows(good & windows.pair == timing.reference,:);
    t = (w.time_sec-usable_sec(1))/usable_duration;
    bin = min(10,1+floor(10*t));
    timing.segment_holdout_sec = nan(max(w.segment),1);
    for s = unique(w.segment)'
        keep = w.segment ~= s;
        if ~has_coverage(t(keep),bin(keep),limits)
            continue
        end
        try
            changes = [];
            if timing.reference=="ECG" && ismember('ecg_fold_change',w.Properties.VariableNames)
                changes = w.ecg_fold_change(keep,:);
            end
            line = validate_fit(t(keep),w.delay_sec(keep),bin(keep),limits,label,timing.reference,changes);
        catch exception
            if ~startsWith(exception.identifier,'fit_physiology_alignment:')
                rethrow(exception)
            end
            continue
        end
        timing.segment_holdout_sec(s) = median(w.delay_sec(~keep)-design(t(~keep),limits.cuts)*line');
    end
end
fprintf('  Selected %s, advance %+.2f ms at first trigger, drift %+.3f ppm\n', ...
    timing.reference,1000*timing.offset_sec,1e6*timing.drift_sec_per_sec)
end

function [covered,populated] = has_coverage(t,bin,limits)
populated = find(accumarray(bin,ones(size(bin)),[10 1]) >= limits.min_per_bin);
covered = numel(t) >= limits.min_windows && numel(populated) >= limits.min_bins && ...
    populated(1) == 1 && populated(end) == 10 && max(diff([0;sort(t);1])) <= limits.max_gap;
end

function [line,p95,medians,local_p95,residual] = validate_fit(t,y,bin,limits,label,pair,changes)
% Equally weight time blocks and limit the influence of isolated bad peaks.
blocks = unique(bin);
fixed = [];
if ~isempty(changes), fixed = limits.fixed_steps; end
% Split a bin straddling an EDF restart, but hold out the entire bin
% together. An ordinary HD disconnect never creates a new intercept.
era = 1+sum(t>=limits.cuts,2);
[cells,~,group] = unique([bin era],'rows');
n = numel(limits.cuts)+1;
local_p95 = nan(1,3*n);
if ~isempty(limits.cuts)
    third = 3*(era-1)+1+sum(t>=limits.thirds(era,:),2);
    assert(all(accumarray(era,1,[n 1])>=10) && ...
        all(accumarray(third,1,[3*n 1])>=limits.min_per_bin), ...
        'fit_physiology_alignment:RestartCoverage', ...
        '%s %s needs ten windows per EDF interval with at least two in each local third.',label,pair)
    % Every intercept must remain supported when an entire global bin
    % is withheld, even if the interval is late in the recording.
    populated = accumarray(group,1)>=limits.min_per_bin;
    assert(all(accumarray(cells(populated,2),1,[n 1])>=2), ...
        'fit_physiology_alignment:RestartCoverage', ...
        '%s %s needs two populated recording-wide bins per EDF interval for global holdouts.',label,pair)
end
x = accumarray(group,t,[],@median);
d = accumarray(group,y,[],@median);
line = median_line(x,d,cells(:,2),false,fixed);
folds = zeros(numel(blocks),numel(line));
% A position refit supplies independently calibrated delays for each fold.
% The held-out tenth contributes to neither calibration nor clock fitting.
training = repmat(d,1,numel(blocks));
for k = 1:numel(blocks)
    keep = cells(:,1) ~= blocks(k);
    if ~isempty(changes)
        fold_y = y+changes(:,blocks(k));
        training(:,k) = accumarray(group,fold_y,[],@median);
    end
    folds(k,:) = median_line(x(keep),training(keep,k),cells(keep,2),false,fixed);
end
models = [line;folds];
predictions = [models models*limits.design'];
if any(max(predictions,[],1)-min(predictions,[],1) > limits.stability)
    error('fit_physiology_alignment:UnstableTiming', ...
        '%s %s offset or drift changes by over %.1f ms under block deletion.', ...
        label,pair,limits.stability*1000)
end
if all(abs(predictions(:,2)) <= limits.negligible)
    % A tightly bounded zero drift is a meaningful estimate.
    line = median_line(x,d,cells(:,2),true,fixed);
    for k = 1:numel(blocks)
        keep = cells(:,1) ~= blocks(k);
        folds(k,:) = median_line(x(keep),training(keep,k),cells(keep,2),true,fixed);
    end
elseif min(predictions(:,2)) <= 0 && max(predictions(:,2)) >= 0
    error('fit_physiology_alignment:AmbiguousDrift', ...
        '%s %s cannot distinguish drift from zero within %.1f ms.', ...
        label,pair,limits.negligible*1000)
end
if max(abs(limits.design*line'+limits.added)) > limits.max_delay
    error('fit_physiology_alignment:SearchLimit', ...
        '%s %s delay approaches the lag search boundary.',label,pair)
end
[~,index] = ismember(bin,blocks);
calibrated = y;
if ~isempty(changes)
    y = y+changes(sub2ind(size(changes),(1:numel(bin))',bin));
end
residual = y-sum(design(t,limits.cuts).*folds(index,:),2);
medians = nan(10,1);
medians(blocks) = arrayfun(@(k) median(residual(bin==k)),blocks);
errors = sort(abs(residual));
p95 = errors(ceil(0.95*numel(errors)));
if p95 > limits.prediction
    error('fit_physiology_alignment:PoorPrediction', ...
        '%s %s held-out error %.1f ms exceeds %.1f ms.', ...
        label,pair,1000*p95,1000*limits.prediction)
end
if ~isempty(limits.cuts)
    % Recompute the global bin medians from training observations only.
    % A local third may cut across one or more global bin boundaries.
    % Keep the ordinary drift model selected by the ten global folds.
    for k = 1:3*n
        keep = third~=k;
        if ~isempty(changes)
            y = calibrated+changes(:,10+k);
        end
        [training,~,idx] = unique([bin(keep) era(keep)],'rows');
        model = median_line(accumarray(idx,t(keep),[],@median), ...
            accumarray(idx,y(keep),[],@median),training(:,2),line(2)==0,fixed);
        errors = sort(abs(y(~keep)-design(t(~keep),limits.cuts)*model'));
        local_p95(k) = errors(ceil(0.95*numel(errors)));
        if local_p95(k)>limits.prediction
            error('fit_physiology_alignment:PoorPrediction', ...
                ['%s %s EDF interval %d, local third %d held-out error %.1f ms ' ...
                 'exceeds %.1f ms.'],label,pair,ceil(k/3),mod(k-1,3)+1, ...
                1000*local_p95(k),1000*limits.prediction)
        end
    end
end
end

function line = median_line(x,y,era,zero_drift,fixed)
% Only within-interval slopes inform the shared Theil-Sen estimate.
% The signed changes of successive intercepts accumulate in EDF time.
slope = 0;
if ~zero_drift
    [i,j] = find(triu(era==era',1));
    assert(~isempty(i),'fit_physiology_alignment:RestartCoverage', ...
        'No within-interval slope remains after holding out observations.')
    slope = median((y(i)-y(j))./(x(i)-x(j)));
end
if isempty(fixed)
    offsets = accumarray(era,y-slope*x,[],@median);
    line = [offsets(1) slope diff(offsets)'];
else
    % Only the ordinary slope and intercept are free. Keep the measured
    % restart increment exactly once, including zero at a verified gap.
    shifts = [0;cumsum(fixed(:))];
    line = [median(y-slope*x-shifts(era)) slope fixed];
end
end

function A = design(t,cuts)
A = [ones(size(t)) t t>=cuts];
end
