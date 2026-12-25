function [summary,failure,confirmed] = verify_drift_zone(before,after,zone,width_sec)
%VERIFY_DRIFT_ZONE Check delivered delays locally without fitting a new line.
% BEFORE and AFTER contain one segment-local pair. Use the same observation
% width as fit_drift_zone (seconds). Positive and negative changes receive
% the same checks. The regions intentionally overlap at both boundaries.
u = zone(1);
v = zone(2);
assert(all(isfinite([u v width_sec])) && width_sec>0 && u<v, ...
    'verify_drift_zone:InvalidZone','Expected increasing boundaries and a positive width.')
half = width_sec/2;
radius = max(2*width_sec,min(30,max(15,(v-u)/4)));
region = ["before";"onset";"interior";"end";"after"];
start_sec = [u-120; u-radius; u+half; v-radius; v+half];
end_sec = [u-half; u+radius; v-half; v+radius; v+120];
summary = table(region,start_sec,end_sec,zeros(5,1),zeros(5,1), ...
    nan(5,1),nan(5,1),repmat("verified",5,1), ...
    'VariableNames',{'region','start_sec','end_sec','tested','matched', ...
    'median_sec','p95_abs_sec','status'});

% Window centers coincide across pairs. Even a matching sign and time on
% another lead cannot verify the selected pair. QRS tables have no pair.
if ismember('pair',before.Properties.VariableNames) && ~isempty(before)
    assert(all(before.pair==before.pair(1)) && ismember('pair',after.Properties.VariableNames), ...
        'verify_drift_zone:InvalidPair','Expected one labeled comparison before and after resampling.')
    after = after(after.pair==before.pair(1),:);
end
% Match the very same EDF fiducial, allowing for sub-sample peak refinement.
% Rejected beats, new peaks, duplicate times and sign reversals cannot add
% support. Each delivered observation may be used only once.
before = accepted(before);
after = accepted(after);
t = before.time_sec;
residual = nan(size(t));
used = false(height(after),1);
for j = 1:numel(t)
    distance = abs(after.time_sec-t(j));
    distance(used | sign(after.peak_r)~=sign(before.peak_r(j))) = Inf;
    [dt,k] = min(distance);
    if ~isempty(dt) && dt<=0.001
        residual(j) = after.delay_sec(k);
        used(k) = true;
    end
end
confirmed = after(used,:);

% Require observations on both sides of each boundary. Keep straddling
% windows out of the interior and flank estimates, where they could hide
% a gap. The interior coverage rule mirrors the pre-resampling fit.
minimum = [3 2 5 2 3];
for i = 1:height(summary)
    tested = t>=start_sec(i) & t<=end_sec(i);
    matched = tested & isfinite(residual);
    count = nnz(matched);
    summary.tested(i) = nnz(tested);
    summary.matched(i) = count;
    if count>0
        errors = sort(abs(residual(matched)));
        summary.p95_abs_sec(i) = errors(ceil(0.95*count));
        summary.median_sec(i) = median(residual(matched));
    end
    times = t(matched);
    if count<max(minimum(i),0.8*nnz(tested)) || ...
            (i==2 && ~(any(times<u) && any(times>u))) || ...
            (i==4 && ~(any(times<v) && any(times>v))) || ...
            (i==3 && max(diff([u; times; v]))>0.45*(v-u))
        summary.status(i) = "insufficient evidence";
    elseif summary.p95_abs_sec(i)>0.015 || abs(summary.median_sec(i))>0.010
        summary.status(i) = "residual delay";
    end
end

% A missing small correction can leave a sustained change below 15 ms.
% Compare two-minute flank medians against the 5 ms local stability budget.
failure = [];
missing = summary.status=="insufficient evidence";
bad = summary.status=="residual delay";
change = summary.median_sec(5)-summary.median_sec(1);
if any(missing)
    failure = MException('verify_drift_zone:InsufficientEvidence', ...
        'Zone %.2f–%.2f s lacks confirmed observations in %s.', ...
        u,v,strjoin(region(missing),', '));
elseif any(bad)
    failure = MException('verify_drift_zone:ResidualDelay', ...
        'Zone %.2f–%.2f s exceeds the delivered delay limits in %s.', ...
        u,v,strjoin(region(bad),', '));
elseif abs(change)>0.005
    summary.status([1 5]) = "residual change";
    failure = MException('verify_drift_zone:ResidualChange', ...
        'Zone %.2f–%.2f s retains a %+.2f ms change between flanks.', ...
        u,v,1000*change);
end
if ~isempty(failure) && nargout<2
    throw(failure)
end
end

function w = accepted(w)
keep = w.status=="accepted" & isfinite(w.time_sec) & isfinite(w.delay_sec) & ...
    isfinite(w.peak_r) & w.peak_r~=0;
w = w(keep,:);
[~,idx] = unique(w.time_sec);
w = w(idx,:);
end
