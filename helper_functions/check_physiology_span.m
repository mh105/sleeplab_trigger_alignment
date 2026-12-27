function [change,conflict,reason] = check_physiology_span(t,y)
%CHECK_PHYSIOLOGY_SPAN Test sorted residuals in one uninterrupted interval.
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
