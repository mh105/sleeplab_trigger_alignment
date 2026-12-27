function [out,changes,blocks,method] = secondary_ecg_blocks(w,windows,fit,position,thirds)
%SECONDARY_ECG_BLOCKS Validate ECG bias against a fixed scalp reference.
% Prefer direct evidence. When it is sparse, pool simultaneous waveform
% data from the same reference. Keep segment and clinical boundaries.
out = [];
changes = [];
blocks = table();
method = "";
ecg = fit.pair_names=="ECG";
if fit.pair_status(ecg)~="eligible", return, end
ref = fit.pair_names==fit.reference;
delta = fit.pair_models_sec(ecg,:)-fit.pair_models_sec(ref,:);
if abs(delta(2))>.015, return, end
% Check both limits of each fitted interval, including accumulated steps.
edges = [0 1];
offset = delta(1);
if ~isempty(thirds)
    shifts = fit.pair_restart_shifts_sec;
    edges = ([thirds(1:3:end,1) thirds(3:3:end,2)]-fit.usable_sec(1))/diff(fit.usable_sec);
    offset = offset+[0;cumsum(shifts(ecg,:)-shifts(ref,:))'];
end
if any(abs(offset+edges*delta(2))>.025,'all'), return, end

% Exclude disputed neighborhoods and filter overlap at the edges of
% training tenths. Keep every original ECG window in the scoring grid.
rows = windows.pair=="ECG" & windows.status=="accepted";
allow = isfinite(w.code) & isfinite(w.episode);
if isfield(position,'omit'), allow = allow & ~position.omit(rows); end
width = position.widths;
if isscalar(width), width = repmat(width,max(w.segment),1); end
guard = width(w.segment(:));
guard = guard(:)+6;
edges = linspace(fit.usable_sec(1),fit.usable_sec(2),11);
allow = allow & min(abs(w.time_sec-edges(2:10)),[],2)>guard;
blocks = paired_blocks(w(allow & isfinite(w.difference_sec),:));
[out,changes,insufficient] = predict(w,blocks,edges,thirds);
method = "paired block";
if ~insufficient || ~isfield(position,'collect'), return, end

% Compute additive sums lazily, once per candidate clock. Fragments
% cannot make an individual match, train a clock or override a conflict.
moments = position.collect(fit);
ref_rows = windows.pair==fit.reference & windows.status=="accepted";
polarity = sign(median(sign(windows.peak_r(ref_rows))));
codes = position.codes;
indices = find(rows);
codes(indices(~allow)) = NaN;
for retry = [false true]
    source = moments;
    if ~retry && ismember('fragment_n',source.Properties.VariableNames)
        source = removevars(source,'fragment_n');
    end
    [~,blocks] = measure_ecg_position_bias(windows,source,codes,position.episodes,position.fs,fit);
    if any(blocks.status=="conflict") || any(sign(blocks.peak_r(blocks.status=="confirmed"))~=polarity)
        return
    end
    [out,changes,insufficient] = predict(w,blocks(blocks.status=="confirmed",:),edges,thirds);
    method = "pooled";
    if retry, method = "pooled with fragments"; end
    if ~insufficient || ~ismember('fragment_n',moments.Properties.VariableNames) || ...
            ~any(moments.fragment_n>0), break, end
end
end

function b = paired_blocks(w)
[g,b] = findgroups(w(:,{'segment','era','code','episode','bin'}));
if isempty(w), return, end
b.windows = accumarray(g,1);
b.start_sec = accumarray(g,w.time_sec,[],@min);
b.end_sec = accumarray(g,w.time_sec,[],@max);
b.bias_sec = accumarray(g,w.difference_sec,[],@median);
b = b(b.windows>=5,:);
end

function [out,changes,insufficient] = predict(w,blocks,edges,thirds)
out = [];
changes = [];
insufficient = true;
if isempty(blocks), return, end
if any(~isfinite(blocks.bias_sec) | abs(blocks.bias_sec)>.025)
    insufficient = false;
    return
end
w.expected_sec(:) = NaN;
w.train_count(:) = 0;
w.constant_sec(:) = NaN;
w.validation_group = nan(height(w),1);
w.calibration = repmat("unsupported",height(w),1);
training = nan(height(w),10+size(thirds,1));
interval = findgroups(w.segment,w.era);
missing = false;
for j = unique(interval)'
    idx = find(interval==j);
    b = blocks(blocks.segment==w.segment(idx(1)) & blocks.era==w.era(idx(1)),:);
    % A sparse interval cannot authorize a retry before the other
    % intervals have had a chance to veto it, in either time order.
    if isempty(b), missing = true; continue, end
    local = w(idx,:);
    % Prefer a reproducible position effect only when it improves on
    % the constant on independent, simultaneous measurements.
    [pred,folds,conflict] = by_position(local,b,thirds);
    if conflict, insufficient = false; return, end
    if isempty(pred)
        [pred,folds,conflict] = constant(local,b,edges,thirds);
        if conflict, insufficient = false; return, end
    end
    if isempty(pred) || nnz(isfinite(pred.expected_sec))<.8*height(pred)
        missing = true;
        continue
    end
    w(idx,:) = pred;
    training(idx,:) = folds;
end
if missing, return, end
known = isfinite(w.expected_sec);
if any(~isfinite(training(known,:)),'all'), return, end
insufficient = false;
% The diagnostic ECG fit uses its own intercept, drift and restart steps.
% Rebuild training labels without the held tenth or local restart third.
changes = zeros(size(training));
changes(known,:) = w.expected_sec(known)-training(known,:);
out = w;
end

function [out,training,conflict] = constant(w,b,edges,thirds)
out = [];
conflict = false;
training = nan(height(w),10+size(thirds,1));
% Weight each recording tenth once. Neither time-varying discrepancies
% nor a position-specific disagreement can be averaged into a constant.
v = splitapply(@median,b.bias_sec,findgroups(b.bin));
if numel(v)<3 || sum(b.windows)<10 || ...
        max(b.end_sec)-min(b.start_sec)<.5*range(w.time_sec), return, end
center = median(v);
by_code = splitapply(@median,b.bias_sec,findgroups(b.code));
if range(v)>.005 || range(by_code)>.005
    conflict = true;
    return
end
use = isfinite(w.code) & isfinite(w.episode);
for j = 1:size(training,2)
    if j<=10
        train = b.bin~=j;
    else
        span = thirds(j-10,:);
        train = b.end_sec<span(1)-66 | b.start_sec>=span(2)+66;
    end
    if numel(unique(b.bin(train)))<2, return, end
    bias = median(splitapply(@median,b.bias_sec(train),findgroups(b.bin(train))));
    training(use,j) = bias;
    if j>10, continue, end
    here = use & w.bin==j;
    w.expected_sec(here) = bias;
    w.train_count(here) = sum(b.windows(train));
    w.exclude_start_sec(here) = edges(j);
    w.exclude_end_sec(here) = edges(j+1);
end
% Every block must be predicted from the other tenths. Check the gain
% against zero even when only one native position occurs.
held = training(find(use,1),b.bin)';
error = abs(b.bias_sec-held);
if median(abs(b.bias_sec)-error)<.001 || any(error>.015)
    conflict = true;
    return
end
w.constant_sec(use) = center;
w.calibration(use) = "constant";
w.validation_group(use) = 0;
out = w;
end

function [out,training,conflict] = by_position(w,b,thirds)
out = [];
conflict = false;
training = nan(height(w),10+size(thirds,1));
gain = [];
for code = unique(b.code)'
    same = b.code==code;
    if nnz(accumarray(findgroups(b.episode(same)),b.windows(same))>=5)<2 || ...
            numel(unique(b.bin(same)))<2, continue, end
    center = median(b.bias_sec(same));
    use = w.code==code;
    for j = 1:size(training,2)
        if j<=10
            train = b.bin~=j;
            test = use & w.bin==j;
        else
            span = thirds(j-10,:);
            train = b.end_sec<span(1)-66 | b.start_sec>=span(2)+66;
            test = use & w.time_sec>=span(1) & w.time_sec<span(2);
        end
        training(use,j) = median(b.bias_sec(train & same));
        % A local restart third can include multiple tenths of one visit.
        for key = unique([w.episode(test) w.bin(test)],'rows')'
            e = key(1);
            here = test & w.episode==e & w.bin==key(2);
            i = find(here,1);
            other = train & b.episode~=e & b.bin~=w.bin(i) & ...
                (b.end_sec<w.exclude_start_sec(i) | b.start_sec>w.exclude_end_sec(i));
            n = sum(b.windows(other & same));
            training(here,j) = NaN;
            if n<5, continue, end
            bias = median(b.bias_sec(other & same));
            training(here,j) = bias;
            if j>10, continue, end
            if abs(bias-center)>.005, return, end
            w.expected_sec(here) = bias;
            w.train_count(here) = n;
            target = same & b.episode==e & b.bin==j;
            % A strong pooled peak may have no individually accepted
            % scalp windows. Do not let the median hide a contradiction.
            if any(abs(b.bias_sec(target)-bias)>.015)
                conflict = true;
                return
            end
            if any(target) && numel(unique(b.code(other)))>=2
                base = median(splitapply(@median,b.bias_sec(other),findgroups(b.code(other))));
                w.constant_sec(here) = base;
                y = b.bias_sec(target);
                gain = [gain;abs(y-base)-abs(y-bias)]; %#ok<AGROW>
            end
        end
    end
    held = use & isfinite(w.expected_sec);
    if numel(unique(w.episode(held)))<2, return, end
    w.calibration(held) = "position";
    w.validation_group(held) = code;
end
known = isfinite(w.expected_sec);
if nnz(known)>=.8*height(w) && numel(unique(w.code(known)))>=2 && ...
        ~isempty(gain) && median(gain)>=.001
    out = w;
end
end
