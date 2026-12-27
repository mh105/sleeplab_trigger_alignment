function q = validate_secondary_ecg(windows,fit,position,global_check)
%VALIDATE_SECONDARY_ECG Predict a secondary ECG discrepancy on a fixed clock.
% Train on simultaneous ECG minus scalp delays. A timing error common to
% both measurements cancels and cannot become a position correction.
q = [];
ecg = fit.pair_names=="ECG";
if fit.reference=="ECG" || ~ismember(fit.pair_status(ecg),["eligible","insufficient coverage"])
    return
end
% Never use interval-specific predictions to erase a disagreement about
% the size of a clinical restart, even if the flanks have sparse evidence.
if isfield(fit,'pair_restart_shifts_sec') && ...
        any(range(fit.pair_restart_shifts_sec(fit.pair_status=="eligible",:),1)>.015)
    return
end
rows = windows.pair=="ECG" & windows.status=="accepted";
if nnz(rows)<20 || ~any(isfinite(position.codes(rows))), return, end
beats = windows(rows,:);
if any(~isfinite(beats.peak_r) | beats.peak_r==0) || ...
        any(splitapply(@(x) abs(mean(sign(x))),beats.peak_r,findgroups(beats.segment))<.8)
    return
end
% Even a clinical restart with a zero fitted step separates training sets.
intervals = fit;
if isfield(position,'restarts') && ~isempty(position.restarts)
    intervals.restarts = position.restarts;
    intervals.restarts.shift_sec = zeros(height(position.restarts),1);
    if isfield(fit,'restarts')
        [~,idx] = ismember(fit.restarts.gap_end_sec,position.restarts.gap_end_sec);
        intervals.restarts.shift_sec(idx) = fit.restarts.shift_sec;
    end
end
info = ecg_position_report(windows,intervals,position.codes,position.episodes,position.widths);
w = info.windows(:,{'segment','era','time_sec','bin','code','episode', ...
    'exclude_start_sec','exclude_end_sec','residual_sec','expected_sec'});
w.difference_sec = info.windows.("minus_"+fit.reference+"_sec");
w.train_count = zeros(height(w),1);
w.constant_sec = nan(height(w),1);
paired = isfinite(w.difference_sec) & isfinite(w.code) & isfinite(w.episode);
available = paired;
if isfield(position,'omit'), available = paired & ~position.omit(rows); end
group = findgroups(w.segment,w.era,w.code);
for k = unique(group(paired))'
    use = group==k;
    i = find(use,1);
    same = available & w.segment==w.segment(i) & w.era==w.era(i);
    for e = unique(w.episode(use))'
        here = use & w.episode==e;
        for b = unique(w.bin(here))'
            test = here & w.bin==b;
            j = find(test,1);
            train = same & w.bin~=b & w.episode~=e & ...
                (w.time_sec<w.exclude_start_sec(j) | w.time_sec>w.exclude_end_sec(j));
            other = train & use;
            w.train_count(test) = nnz(other);
            if nnz(other)<5, continue, end
            w.expected_sec(test) = median(w.difference_sec(other));
            % Balance the competing constant across positions.
            if numel(unique(w.code(train)))>=2
                w.constant_sec(test) = median(splitapply(@median,w.difference_sec(train),findgroups(w.code(train))));
            end
        end
    end
    held = use & paired & isfinite(w.expected_sec);
    if nnz(held)<10 || nnz(accumarray(findgroups(w.episode(held)),1)>=5)<2
        w.expected_sec(use) = NaN;
        continue
    end
    estimate = median(w.difference_sec(use & available));
    pred = w.expected_sec(use & isfinite(w.expected_sec));
    if any(abs(pred)>.025 | abs(pred-estimate)>.005), return, end
end
known = isfinite(w.expected_sec);
tested = known & paired & isfinite(w.constant_sec);
gain = abs(w.difference_sec-w.constant_sec)-abs(w.difference_sec-w.expected_sec);
interval = findgroups(w.segment,w.era);
position_ok = nnz(known)>=.8*height(w);
for j = unique(interval(known))'
    use = tested & interval==j;
    if numel(unique(w.code(use)))<2 || median(gain(use))<.001
        position_ok = false;
    end
end
blocks = table();
method = "position";
changes = [];
% Only fitted steps introduce extra holdouts in the diagnostic model.
% All outage boundaries above still constrain training and pooling.
restarts = table();
if isfield(fit,'restarts'), restarts = fit.restarts; end
thirds = zeros(0,2);
if ~isempty(restarts)
    left = [fit.usable_sec(1);max(restarts.gap_end_sec,restarts.flat_end_sec)];
    right = [min(restarts.gap_start_sec,restarts.flat_start_sec);fit.usable_sec(2)];
    edges = left+(right-left)*(0:3)/3;
    thirds = [reshape(edges(:,1:3)',[],1) reshape(edges(:,2:4)',[],1)];
end
if ~position_ok
    % A separate, recording-wide test. Local peaks alone cannot initiate
    % the constant-bias fallback. Never retry a failed timing validation.
    if ~global_check, return, end
    [w,changes,blocks,method] = secondary_ecg_blocks(w,windows,intervals,position,thirds);
    if isempty(w), return, end
    known = isfinite(w.expected_sec);
    method = method+" "+strjoin(unique(w.calibration(known)),"/");
    gain = abs(w.difference_sec)-abs(w.difference_sec-w.expected_sec);
    tested = known & paired;
end
% Keep unsupported positions in the denominator with zero allowance.
w.error_sec = w.residual_sec;
w.error_sec(known) = w.error_sec(known)-w.expected_sec(known);
raw = p95(w.residual_sec);
scored = p95(w.error_sec);
if ~isfinite(scored) || scored>.015 || scored>=raw, return, end
if ~isempty(blocks)
    % Check ECG in rare positions even when the interval-wide constant
    % is supported by simultaneous pairs from another position.
    for k = unique(group(w.calibration=="constant"))'
        if p95(w.error_sec(group==k & known))>.015, return, end
    end
    group = findgroups(w.segment,w.era,w.validation_group);
end
for k = unique(group(known))'
    use = known & group==k;
    shared = use & paired;
    if ~any(shared) || p95(w.error_sec(use))>.015 || p95(w.difference_sec(shared)-w.expected_sec(shared))>.015
        return
    end
end
% Recheck the ECG model for a global disagreement. Only this diagnostic
% sees adjusted observations. Never replace a raw fit or promote ECG.
model = [];
shifts = [];
if global_check && fit.pair_status(ecg)=="eligible"
    beats.delay_sec(known) = beats.delay_sec(known)-w.expected_sec(known);
    if isempty(changes)
        changes = diagnostic_folds(w,group,available,thirds);
    end
    beats.ecg_validation_change = changes;
    try
        check = @() fit_physiology_alignment(beats,fit.usable_sec(2),[],fit.usable_sec,fit.zones,restarts); %#ok<NASGU>
        [~,diagnostic] = evalc('check()');
    catch exception
        if ~startsWith(exception.identifier,'fit_physiology_alignment:'), rethrow(exception), end
        return
    end
    model = diagnostic.pair_models_sec(ecg,:);
    if ~isempty(restarts), shifts = diagnostic.pair_restart_shifts_sec(ecg,:); end
end
q = struct('windows',w,'global_check',global_check,'model_sec',model,'shifts_sec',shifts, ...
    'method',method,'blocks',blocks, ...
    'raw_p95_sec',raw,'scored_p95_sec',scored,'gain_sec',median(gain(tested)));
end

function changes = diagnostic_folds(w,group,available,thirds)
% The validation model must not see the test tenth through another
% row's bias estimate. Fit the training labels on the training side only.
% The held-out rows still exclude their whole episode and recording bin.
changes = zeros(height(w),10+size(thirds,1));
for k = unique(group(isfinite(w.expected_sec)))'
    use = group==k & isfinite(w.expected_sec);
    for j = 1:size(changes,2)
        if j<=10
            train = available & group==k & w.bin~=j;
            test = use & w.bin==j;
        else
            edge = thirds(j-10,:);
            train = available & group==k & (w.time_sec<edge(1)-66 | w.time_sec>=edge(2)+66);
            test = use & w.time_sec>=edge(1) & w.time_sec<edge(2);
            for i = find(test)'
                other = train & w.bin~=w.bin(i) & w.episode~=w.episode(i) & ...
                    (w.time_sec<w.exclude_start_sec(i) | w.time_sec>w.exclude_end_sec(i));
                changes(i,j) = w.expected_sec(i)-training_bias(w.difference_sec(other));
            end
        end
        changes(use & ~test,j) = w.expected_sec(use & ~test)-training_bias(w.difference_sec(train));
    end
end
end

function bias = training_bias(x)
bias = 0;
if numel(x)>=5, bias = median(x); end
end

function value = p95(y)
y = sort(abs(y));
value = y(ceil(.95*numel(y)));
end
