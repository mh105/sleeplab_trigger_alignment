function q = ecg_position_report(windows,fit,codes,episodes,widths)
%ECG_POSITION_REPORT Diagnose morphology-dependent ECG delays on a frozen fit.
% Group only within uninterrupted HD and clinical intervals. All times in
% this table use the recording clock. Nothing here enters the sampling map.
rows = windows.pair=="ECG" & windows.status=="accepted";
w = windows(rows,{'time_sec','segment','delay_sec'});
w.code = codes(rows);
w.episode = episodes(rows);
w.residual_sec = w.delay_sec-physiology_delay(fit,w.time_sec);
w.bin = min(10,1+floor(10*(w.time_sec-fit.usable_sec(1))/diff(fit.usable_sec)));
w.era = ones(height(w),1);
if isfield(fit,'restarts') && ~isempty(fit.restarts)
    w.era = 1+sum(w.time_sec>=fit.restarts.gap_end_sec',2);
end
% At equal window centers any common timing error cancels in the difference.
% Keep the individual comparisons separate from the pooled scalp evidence.
for pair = ["Mastoid" "EOG_M2" "EOG_bipolar"]
    scalp = windows(windows.pair==pair & windows.status=="accepted",:);
    [shared,i] = ismember([w.segment w.time_sec],[scalp.segment scalp.time_sec],'rows');
    difference = nan(height(w),1);
    difference(shared) = w.delay_sec(shared)-scalp.delay_sec(i(shared));
    w.("minus_"+pair+"_sec") = difference;
end
w.predicted_sec = nan(height(w),1);
w.expected_sec = w.predicted_sec;
w.exclude_start_sec = w.predicted_sec;
w.exclude_end_sec = w.predicted_sec;
w.train_count = zeros(height(w),1);
% Exclude every center in the same position episode (including rejected
% windows), the test tenth and overlapping filter padding. Position is
% observed separately from the ECG. A single prolonged stay cannot train itself.
valid = isfinite(w.code) & isfinite(w.episode);
if isscalar(widths), widths = repmat(widths,max([1;w.segment]),1); end
for id = unique(w.episode(valid))'
    episode = w.episode==id;
    s = w.segment(find(episode,1));
    t = windows.time_sec(episodes==id & windows.segment==s);
    first = min(t)-widths(s)-6;
    last = max(t)+widths(s)+6;
    w.exclude_start_sec(episode) = first;
    w.exclude_end_sec(episode) = last;
    for b = unique(w.bin(episode))'
        test = episode & w.bin==b;
        i = find(test,1);
        train = valid & w.code==w.code(i) & w.segment==s & w.era==w.era(i) & ...
            w.bin~=b & (w.time_sec<first | w.time_sec>last);
        w.train_count(test) = nnz(train);
        if nnz(train)>=5
            w.predicted_sec(test) = median(w.residual_sec(train));
        end
    end
end
q.windows = w;
q.active = false;
q.drift_difference_sec = NaN;
q.summary = table();
if ~any(valid), return, end
% Compare slopes of time-bin medians within the same position. Remove
% validated ramps and restart steps, leaving ordinary drift in place.
[group,s,e,c,b] = findgroups(w.segment,w.era,w.code,w.bin);
use = ~isnan(group);
n = accumarray(group(use),1);
t = accumarray(group(use),w.time_sec(use),[],@median);
y = accumarray(group(use),w.residual_sec(use)+fit.drift_sec_per_sec*w.time_sec(use),[],@median);
[i,j] = find(triu(s==s' & e==e' & c==c' & n>=3 & n'>=3,1));
if numel(i)>=6 && numel(unique(c(i)))>=2 && range(b([i;j]))>=5
    alternative = median((y(j)-y(i))./(t(j)-t(i)));
    q.drift_difference_sec = (alternative-fit.drift_sec_per_sec)*diff(fit.usable_sec);
end
[group,segment,era,code] = findgroups(w.segment,w.era,w.code);
stats = nan(numel(code),8);
for k = 1:numel(code)
    z = w(group==k,:);
    r = z.residual_sec;
    known = isfinite(z.predicted_sec);
    err = r(known)-z.predicted_sec(known);
    stats(k,:) = [height(z) numel(unique(z.episode)) median(r) median(abs(r-median(r))) ...
        nnz(known) median(abs(r(known))) median(abs(err)) median(z.minus_Mastoid_sec,'omitnan')];
end
q.summary = [table(segment,era,code) array2table(stats,'VariableNames', ...
    {'windows','episodes','median_sec','mad_sec','predicted','raw_mae_sec', ...
    'predicted_mae_sec','median_ecg_minus_mastoid_sec'})];
end
