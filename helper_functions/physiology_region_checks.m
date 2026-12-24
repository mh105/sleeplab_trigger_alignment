function [regions,failure] = physiology_region_checks(windows,timing,n_segments,delivered)
%PHYSIOLOGY_REGION_CHECKS Test local evidence against one recording clock.
% TIME_SEC and TIMING.USABLE_SEC use elapsed EDF seconds from the first
% matched pulse. DELIVERED checks the remaining delay against zero. The
% caller controls which delivered windows qualify as matched observations.
% Report every segment and every tenth of the usable interval, including
% regions with no observations. Return the failure for use after saving QA.
if nargin < 4
    delivered = false;
end
failure = [];
reference = string(timing.reference);
pairs = unique([reference;windows.pair],'stable');
kind = repmat([repmat("segment",n_segments,1);repmat("bin",10,1)],numel(pairs),1);
index = repmat([(1:n_segments)';(1:10)'],numel(pairs),1);
pair = repelem(pairs,n_segments+10,1);
n = zeros(size(index));
span_sec = nan(size(index));
median_sec = span_sec;
holdout_median_sec = span_sec;
p95_abs_sec = span_sec;
change_sec = span_sec;
status = repmat("unobserved",size(index));
is_failure = false(size(index));

w = sortrows(windows(windows.status == "accepted",:),'time_sec');
t = w.time_sec;
residual = w.delay_sec;
if ~delivered
    residual = residual - physiology_delay(timing,t);
end
fraction = (t-timing.usable_sec(1))/diff(timing.usable_sec);
assert(all(isfinite(residual) & fraction >= 0 & fraction <= 1), ...
    'physiology_region_checks:InvalidObservation', ...
    'Regional checks require finite measurements inside the usable interval.')
bin = min(10,1+floor(10*fraction));
% A noisy secondary trace can only be discounted where the chosen
% reference actually confirms the common clock at the same window centers.
confirmed = t(w.pair == reference & abs(residual) <= 0.015);
for r = 1:numel(index)
    if kind(r) == "segment"
        inside = w.segment == index(r);
    else
        inside = bin == index(r);
    end
    rows = inside & w.pair == pair(r);
    n(r) = nnz(rows);
    if ~n(r)
        continue
    end
    x = t(rows);
    y = residual(rows);
    seg = w.segment(rows);
    span_sec(r) = x(end)-x(1);
    median_sec(r) = median(y);
    if ~delivered && pair(r) == reference
        field = kind(r) + "_holdout_sec";
        if isfield(timing,field) && index(r) <= numel(timing.(field))
            holdout_median_sec(r) = timing.(field)(index(r));
        end
    end
    errors = sort(abs(y));
    p95_abs_sec(r) = errors(ceil(0.95*n(r)));
    status(r) = "consistent";
    if n(r) < 3
        status(r) = "sparse";
    end
    % Never form a run, vote or slope across a trigger or clinical restart.
    % Report a trend only for a single uninterrupted span.
    if isfield(timing,'restarts') && ~isempty(timing.restarts)
        [~,~,seg] = unique([seg sum(x>=timing.restarts.gap_end_sec',2)],'rows');
    end
    for s = unique(seg)'
        local = seg == s;
        times = x(local);
        [change,conflict,reason] = check_span(times,y(local));
        if all(local)
            change_sec(r) = change;
        end
        if ~any(conflict)
            continue
        end
        at = times(conflict);
        supported = isfield(timing,'support') && ismember(pair(r),timing.support);
        persistent_conflict = supported && numel(at) >= 6 && at(end)-at(1) >= 300;
        if pair(r) ~= reference && ~persistent_conflict && ...
                nnz(ismember(at,confirmed)) >= max(3,ceil(0.75*numel(at)))
            status(r) = "review";
            continue
        end
        is_failure(r) = true;
        status(r) = "conflict";
        if isempty(failure)
            failure = MException('physiology_region_checks:InconsistentTiming', ...
                ['%s %d, %s in segment %d has %s between %.1f and %.1f EDF s. ' ...
                 'Review the recording-wide correction.'], ...
                kind(r),index(r),pair(r),s,reason,at(1),at(end));
        end
        break
    end
end
regions = table(kind,index,pair,n,span_sec,median_sec,holdout_median_sec,p95_abs_sec,change_sec,status,is_failure);
if any(status == "review")
    warning('physiology_region_checks:SecondaryDisagreement', ...
        'Secondary timing disagrees where %s confirms the clock. See regional rows marked review.', ...
        reference)
end
end

function [change,conflict,reason] = check_span(t,y)
% Provisional material-error limit for local contradictions. The pooled
% accuracy checks still use their tighter prediction and delivery limits.
limit = 0.050;
change = NaN;
conflict = false(size(y));
reason = "";
n = numel(t);
if n < 3
    return
end
center = median(y);
far = sign(center)*y > limit;
% A majority can be sparse in time. Also check for a short sustained
% disagreement buried in a longer region with a good median.
if nnz(far) >= max(3,ceil(0.6*n))
    conflict = far;
    reason = sprintf('a median residual of %+.1f ms',1000*center);
else
    code = sign(y).*(abs(y) > limit);
    runs = find(abs(code(1:end-2)+code(2:end-1)+code(3:end)) == 3 & ...
        t(3:end)-t(1:end-2) <= 180);
    if ~isempty(runs)
        conflict([runs;runs+1;runs+2]) = true;
        reason = sprintf('sustained residuals exceeding %.0f ms',1000*limit);
    end
end
% Theil-Sen slope, expressed as total change over the observed span.
% Require several points spread across the interval. A long unsupported
% gap or a single outlier should not generate a slope-based rejection.
span = t(end)-t(1);
if n < 6 || span < 180 || max(diff(t)) > span/2
    return
end
[i,j] = find(triu(true(n),1));
slope = median((y(j)-y(i))./(t(j)-t(i)));
change = slope*span;
if abs(change) > limit && ~any(conflict)
    detrended = y-slope*(t-t(1));
    inlier = abs(detrended-median(detrended)) <= 0.015;
    if nnz(inlier) >= ceil(0.75*n)
        conflict = inlier;
        reason = sprintf('a residual trend of %+.1f ms',1000*change);
    end
end
end
