function [summary,blocks] = measure_ecg_position_bias(windows,moments,codes,episodes,fs,fit)
%MEASURE_ECG_POSITION_BIAS Pool scalp evidence relative to simultaneous ECG.
% MOMENTS contains unaveraged sums against the frozen FIT clock, on the
% recording grid. A positive bias means ECG requests a larger HD advance.
% This measures waveform bias only. Application and holdouts are separate.
% Optional fragment_n counts are used only here, within the same position
% episode, recording tenth, clinical interval and trigger segment.
keys = {'pair','segment','era','code'};
fields = [keys {'episode','bin','start_sec','end_sec','windows','retained_sec', ...
    'peak_r','ratio','bias_sec','early_sec','late_sec','fragments','status'}];
blocks = table('Size',[0 numel(fields)],'VariableNames',fields, ...
    'VariableTypes',["string" repmat("double",1,numel(fields)-2) "string"]);
stats = [keys {'blocks','episodes','bins','windows','bias_sec','polarity'}];
summary = table('Size',[0 numel(stats)],'VariableNames',stats, ...
    'VariableTypes',["string" repmat("double",1,numel(stats)-1)]);
if isempty(windows) || isempty(moments), return, end
assert(numel(codes)==height(windows) && numel(episodes)==height(windows), ...
    'measure_ecg_position_bias:GridMismatch','Position labels must match the recording grid.')
codes = codes(:);
episodes = episodes(:);
valid = windows.pair=="ECG" & windows.status=="accepted" & ...
    isfinite(windows.delay_sec) & isfinite(codes) & isfinite(episodes);
ecg = windows(valid,{'segment','time_sec','delay_sec'});
if isempty(ecg), return, end
ecg.code = codes(valid);
ecg.episode = episodes(valid);
ecg.era = ones(height(ecg),1);
ecg.bin = min(10,1+floor(10*(ecg.time_sec-fit.usable_sec(1))/diff(fit.usable_sec)));
if isfield(fit,'restarts') && ~isempty(fit.restarts)
    ecg.era = 1+sum(ecg.time_sec>=fit.restarts.gap_end_sec',2);
end
ecg.residual = ecg.delay_sec-physiology_delay(fit,ecg.time_sec);

% Include weak individual scalp comparisons with valid moments. A moment
% row with no concurrent accepted ECG cannot inform a relative delay.
moments.fragment = false(height(moments),1);
if ismember('fragment_n',moments.Properties.VariableNames)
    use = moments.n==0 & moments.fragment_n>=3*fs & moments.fragment_n<30*fs;
    moments.n(use) = moments.fragment_n(use);
    moments.fragment = use;
end
m = moments(moments.n>0 & ismember(moments.pair,["Mastoid","EOG_M2","EOG_bipolar"]),:);
grid = {'segment','time_sec'};
[shared,i] = ismember(m{:,grid},ecg{:,grid},'rows');
if ~any(shared), return, end
m = [m(shared,:) ecg(i(shared),{'era','code','episode','bin','residual'})];
assert(height(unique(ecg(:,grid)))==height(ecg) && ...
    height(unique(m(:,[grid {'pair'}])))==height(m), ...
    'measure_ecg_position_bias:DuplicateWindows','Duplicate measurements on the recording grid.')
m = sortrows(m,'time_sec');
[group,id] = findgroups(m(:,[keys {'episode','bin'}]));
for k = 1:height(id)
    w = m(group==k,:);
    blocks(k,:) = [id(k,:) measure_block(w,fs)];
end

% Different scalp derivations may have opposite polarities. Within one
% derivation a reversal between position episodes warrants review.
confirmed = blocks.status=="confirmed";
if ~any(confirmed), return, end
polarity = sign(blocks.peak_r);
same = findgroups(blocks.pair,blocks.segment,blocks.era);
for k = unique(same(confirmed)).'
    use = confirmed & same==k;
    if numel(unique(polarity(use)))>1
        blocks.status(use) = "conflict";
    end
end
kept = blocks(blocks.status=="confirmed",:);
if isempty(kept), return, end
[group,summary] = findgroups(kept(:,keys));
distinct = @(x) numel(unique(x));
summary.blocks = accumarray(group,1);
summary.episodes = splitapply(distinct,kept.episode,group);
summary.bins = splitapply(distinct,kept.bin,group);
summary.windows = accumarray(group,kept.windows);
summary.bias_sec = splitapply(@median,kept.bias_sec,group);
summary.polarity = sign(splitapply(@median,kept.peak_r,group));
end

function b = measure_block(w,fs)
b = table(w.time_sec(1),w.time_sec(end),height(w),sum(w.n)/fs,NaN,NaN,NaN,NaN,NaN, ...
    nnz(w.fragment),"sparse",'VariableNames',{'start_sec','end_sec','windows','retained_sec', ...
    'peak_r','ratio','bias_sec','early_sec','late_sec','fragments','status'});
if height(w)<4, return, end
split = ceil(height(w)/2);
% Several short windows must still supply at least a minute of usable
% samples, with evidence in each chronological half of the block.
if b.fragments>0 && (b.retained_sec<60 || ...
        min(sum(w.n(1:split)),sum(w.n(split+1:end)))<15*fs)
    return
end
b.status = "unresolved";
% Reindex x-dependent sums, never the time traces. At relative lag u the
% original lag is u + ECG residual. Keep every lag common to all windows
% on a symmetric grid, with no padding, wraparound, or interpolated gaps.
shift = fs*w.residual;
zero = (size(w.sxy,2)+1)/2;
radius = zero-1-ceil(max(abs(shift)));
if radius<=.15*fs, return, end
query = zero+(-radius:radius)+shift;
lo = floor(query);
frac = query-lo;
idx = (lo-1)*height(w)+(1:height(w))';
next = idx+height(w)*(frac>0);
for name = ["sx","sxx","sxy"]
    x = w.(name);
    w.(name) = x(idx).*(1-frac)+x(next).*frac;
end
% The pooled peak is scalp minus ECG. Publish ECG minus scalp throughout.
[delay,b.peak_r,b.ratio] = pooled_physiology_peak(w,1:height(w),fs);
if ~isfinite(delay) || b.ratio<2, return, end
[first,a] = pooled_physiology_peak(w,1:split,fs);
[last,z] = pooled_physiology_peak(w,split+1:height(w),fs);
b.bias_sec = -delay/1000;
b.early_sec = -first/1000;
b.late_sec = -last/1000;
delays = [first delay last];
if all(isfinite(delays)) && range(delays)<=10 && all(sign([a z])==sign(b.peak_r))
    b.status = "confirmed";
end
end
