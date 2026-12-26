function [result,issue] = pool_physiology_evidence(samples,fit,fs,prior)
%POOL_PHYSIOLOGY_EVIDENCE Test a frozen timing model on other waveforms.
% Sum sample products at each lag, never fitted delays or absolute peaks.
% Half-blocks must locate the peak independently. Check every finer scale
% for contradictions even when an entire recording would agree.
delivery = nargin >= 4;
issue = [];
adjustment = 0;
if delivery && isfield(fit,'ecg_calibration')
    adjustment = fit.ecg_calibration.adjustment_ms;
end
keys = {'pair','segment','time_sec'};
if delivery
    assert(isequal(samples(:,keys),prior.windows(:,keys)), ...
        'pool_physiology_evidence:GridMismatch','Pooled window grid changed at delivery.')
    % Do not substitute newly available windows for the original evidence.
    samples.n(prior.windows.n==0) = 0;
end
result.windows = samples(:,[keys {'n'}]);
result.support = strings(1,0);
result.blocks = table();
for pair = pooled_physiology_pairs(fit)
    rows = samples.pair==pair;
    if ~any(rows), continue, end
    w = samples(rows,:);
    required = delivery && ismember(pair,prior.support);
    changed = required && ~isequal(w.n,prior.windows.n(rows));
    if changed && isempty(issue), issue = lost(pair,'different retained samples'); end
    [blocks,conflict] = check_pair(w,fit,fs);
    if isempty(blocks), continue, end
    if conflict
        blocks.selected(:) = false;
        if isempty(issue)
            issue = MException('pool_physiology_evidence:Conflict', ...
                'Replicated %s timing or polarity contradicts the proposed correction.',pair);
        end
    end
    if delivery
        % Freeze the scale as well as the signal and window membership.
        blocks.selected(:) = false;
        if required && ~changed && ~conflict
            old = prior.blocks(prior.blocks.pair==pair & prior.blocks.selected,:);
            use = blocks.level==old.level(1);
            % The saved blocks were measured on the original ECG clock.
            % A change in HD advance subtracts from every residual delay.
            expected = old.delay_ms-adjustment;
            if ~isequal(blocks.start_sec(use),old.start_sec) || ...
                    ~isequal(blocks.end_sec(use),old.end_sec) || ...
                    ~all(blocks.status(use)=="confirmed" & blocks.thirds_agree(use)) || ...
                    ~isequal(sign(blocks.peak_r(use)),sign(old.peak_r)) || ...
                    any(abs(blocks.delay_ms(use)-expected)>10)
                if isempty(issue), issue = lost(pair,'peak changed after resampling'); end
            elseif adjustment~=0 && ~reproduced(old,blocks.delay_ms(use),fit)
                if isempty(issue), issue = lost(pair,'ECG offset improvement did not reproduce'); end
            else
                blocks.selected(use) = true;
            end
        end
    end
    if any(blocks.selected)
        result.support(end+1) = pair;
    end
    result.blocks = [result.blocks;blocks];
end
if delivery && isempty(issue) && ~all(ismember(prior.support,result.support))
    issue = lost(strjoin(setdiff(prior.support,result.support),', '),'missing evidence');
elseif isempty(issue) && isempty(result.support)
    issue = MException('pool_physiology_evidence:InsufficientEvidence', ...
        'No secondary signal provided reproducible pooled timing evidence.');
end
end

function yes = reproduced(old,delivered,fit)
% A missing adjustment can be smaller than the ordinary 10 ms tolerance.
% Confirm its signed size and an actual improvement on the same samples.
c = fit.ecg_calibration;
yes = true;
for era = unique(old.era).'
    use = old.era==era;
    observed = median(old.delay_ms(use)-delivered(use));
    yes = yes && median(abs(delivered(use))) < median(abs(old.delay_ms(use))) && ...
        abs(observed-c.adjustment_ms)<=min(2,abs(c.adjustment_ms)/2);
end
if old.pair(1)==c.source
    mid = mean(fit.usable_sec);
    for use = {old.end_sec<mid,old.start_sec>=mid}
        yes = yes && median(abs(delivered(use{1}))) < median(abs(old.delay_ms(use{1})));
    end
end
end

function issue = lost(pair,reason)
issue = MException('pool_physiology_evidence:LostCorroboration', ...
    'Pooled %s evidence was lost at delivery (%s).',pair,reason);
end

function [blocks,conflict] = check_pair(w,fit,fs)
% Count only usable original windows. Require support across the recording
% and in every clinical era, even if the primary clock is continuous.
pair = w.pair(1);
t = (w.time_sec-fit.usable_sec(1))/diff(fit.usable_sec);
left = fit.usable_sec(1);
right = fit.usable_sec(2);
if isfield(fit,'restarts') && ~isempty(fit.restarts)
    r = fit.restarts;
    left = [left;max(r.gap_end_sec,r.flat_end_sec)];
    right = [min(r.gap_start_sec,r.flat_start_sec);right];
end
eras = numel(left);
era = 1+sum(w.time_sec>=reshape(left(2:end),1,[]),2);
valid = w.n>0;
if pair=="ECG"
    % An undecided segment cannot supply ECG evidence. Orient a known
    % polarity before combining segments, without choosing a new sign.
    valid = valid & abs(w.polarity)==1;
    w.sxy = w.sxy.*w.polarity;
    w.sx = w.sx.*w.polarity;
end
bins = min(10,1+floor(10*t));
covered = nnz(valid)>=10 && min(t(valid))<=0.2 && max(t(valid))>=0.8 && ...
    nnz(accumarray(bins(valid),1,[10 1])>=2)>=3 && ...
    all(accumarray(era(valid),1,[eras 1])>=4);
% A brief event straddling a split could account for both halves. Check
% disjoint outer thirds of each era as an independent test of drift.
ends = nan(eras,2);
polarity = zeros(eras,1);
for j = 1:eras
    inside = valid & era==j;
    third = (right(j)-left(j))/3;
    first = find(inside & w.time_sec<=left(j)+third);
    last = find(inside & w.time_sec>=right(j)-third);
    if min(numel(first),numel(last))<2, continue, end
    [ends(j,1),a] = peak(w,first,fs);
    [ends(j,2),b] = peak(w,last,fs);
    if all(abs(ends(j,:))<=15) && abs(diff(ends(j,:)))<=10 && sign(a)==sign(b)
        polarity(j) = sign(a);
    end
end

% Never form lagged products across gaps. Only the last level can pool
% products across trigger segments, and never across clinical restarts.
scales = [80 40 20 10];
levels = [string(scales) "segment" "recording"];
blocks = table();
conflict = false;
chosen = false;
for k = 1:numel(levels)
    if k<=numel(scales)
        region = min(scales(k),1+floor(scales(k)*t));
        group = findgroups(era,w.segment,region);
    elseif levels(k)=="segment"
        group = findgroups(era,w.segment);
    else
        group = era;
    end
    ids = unique(group(valid));
    if isempty(ids), break, end
    records = cell(numel(ids),1);
    for j = 1:numel(ids)
        use = find(group==ids(j) & valid);
        records{j} = check_block(w,use,fs);
        records{j}.era = era(use(1));
    end
    b = struct2table(vertcat(records{:}));
    b.pair = repmat(pair,height(b),1);
    b.level = repmat(levels(k),height(b),1);
    b.first_third_ms = ends(b.era,1);
    b.last_third_ms = ends(b.era,2);
    b.thirds_agree = polarity(b.era)==sign(b.peak_r);
    conflict = conflict || any(b.status=="conflict");
    select = covered && ~chosen && all(b.status=="confirmed" & b.thirds_agree);
    chosen = chosen || select;
    b.selected = repmat(select,height(b),1);
    blocks = [blocks;b]; %#ok<AGROW>
end
if isempty(blocks), return, end
signs = sign(blocks.peak_r(blocks.status=="confirmed"));
if numel(unique(signs))>1 || (pair=="ECG" && any(signs<0))
    conflict = true;
end
end

function b = check_block(w,rows,fs)
b = struct('start_sec',w.time_sec(rows(1)),'end_sec',w.time_sec(rows(end)), ...
    'windows',numel(rows),'retained_sec',sum(w.n(rows))/fs,'peak_r',NaN, ...
    'ratio',NaN,'delay_ms',NaN,'early_ms',NaN,'late_ms',NaN,'status',"sparse");
if numel(rows)<4, return, end
b.status = "unresolved";
[b.delay_ms,b.peak_r,b.ratio] = peak(w,rows,fs);
if ~isfinite(b.delay_ms) || b.ratio<2, return, end
split = ceil(numel(rows)/2);
[b.early_ms,early] = peak(w,rows(1:split),fs);
[b.late_ms,late] = peak(w,rows(split+1:end),fs);
delays = [b.early_ms b.delay_ms b.late_ms];
if any(~isfinite(delays)) || range(delays)>10 || ...
        any(sign([early late])~=sign(b.peak_r))
    return
end
if all(abs(delays)<=15)
    b.status = "confirmed";
elseif abs(b.delay_ms)>15
    b.status = "conflict";
end
end

function [delay,r,ratio] = peak(w,rows,fs)
% Full search first. Never restrict the maximization to the expected lag.
delay = NaN;
r = NaN;
ratio = NaN;
n = sum(w.n(rows));
sx = sum(w.sx(rows,:),1);
sy = sum(w.sy(rows));
ex = sum(w.sxx(rows,:),1)-sx.^2/n;
ey = sum(w.syy(rows))-sy^2/n;
if any(ex<=0) || ey<=0, return, end
curve = (sum(w.sxy(rows,:),1)-sx*sy/n)./sqrt(ex*ey);
if any(~isfinite(curve)), return, end
mag = abs(curve);
[amplitude,i] = max(mag);
if amplitude==0 || i==1 || i==numel(mag), return, end
r = curve(i);
dist = abs((1:numel(mag))-i)/fs;
ratio = amplitude/max(mag(dist>0.15));
local = find(mag(2:end-1)>=mag(1:end-2) & mag(2:end-1)>mag(3:end))+1;
near = local(dist(local)>0.015 & dist(local)<=0.15);
if ratio<1.5 || any(mag(near)>=0.9*amplitude), return, end
delta = (mag(i+1)-mag(i-1))/(2*max(eps,2*amplitude-mag(i-1)-mag(i+1)));
delay = 1000*(i-(numel(mag)+1)/2+delta)/fs;
end
