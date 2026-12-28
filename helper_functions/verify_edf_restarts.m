function [report,failure] = verify_edf_restarts(before,fit,confirmed)
%VERIFY_EDF_RESTARTS Bound the residual delay on both sides of each restart.
% Use recording-wide EDF seconds and only regular windows from the adjacent
% segments. At delivery the original accepted windows remain the denominator.
report = table();
failure = [];
if ~isfield(fit,'restarts') || isempty(fit.restarts), return, end
report = fit.restarts;
n = height(report);
report.reference = repmat(string(fit.reference),n,1);
report.status = repmat("verified",n,1);
report.conflict_pair = strings(n,1);
metrics = nan(n,11);
t = before.time_sec;
accepted = before.status=="accepted";
valid = isfinite(before.delay_sec) & isfinite(before.peak_r) & before.peak_r~=0;
if nargin==3
    if ~isequal(t,confirmed.time_sec) || ~isequal(before.segment,confirmed.segment) || ...
            ~isequal(before.pair,confirmed.pair)
        report.status(:) = "window mismatch";
        failure = MException('fit_physiology_alignment:RestartEvidence', ...
            'Restart verification requires identical window times, segments and pairs.');
        if nargout<2, throw(failure), end
        return
    end
    valid = valid & confirmed.status=="accepted" & isfinite(confirmed.peak_r) & ...
        sign(confirmed.peak_r)==sign(before.peak_r);
    residual = confirmed.delay_sec;
else
    residual = before.delay_sec-physiology_delay(fit,t);
end
% Check the same frozen, independently learned ECG expectations before
% and after delivery. Unsupported windows retain their full residual.
if isfield(fit,'ecg_position') && isfield(fit.ecg_position,'refit') && fit.ecg_position.refit
    rows = accepted & before.pair=="ECG";
    residual(rows) = residual(rows)-expected_ecg_bias(fit,before(rows,:));
end
matched = accepted & valid & isfinite(residual);
limit = 0.015;
% A single outer trigger gap can permit a continuity test without a
% separately fitted intercept. Only in this case can another agreeing
% full fit stand in for sparse local measurements of the reference.
continuity = isfield(fit,'restart_continuity_only') && fit.restart_continuity_only && ...
    n==1 && report.shift_sec==0 && report.after_segment==report.before_segment+1;
if continuity && nargin==3
    % No switching witnesses in response to lost or changed matches.
    report.reference = fit.restart_checks.reference;
end
pairs = unique([string(fit.reference); report.reference; before.pair],'stable');
for i = 1:n
    % Clinical leads and the DC line can go flat at different times.
    % Exclude both the clinical outage and the unmatched trigger interval.
    left = min(report.flat_start_sec(i),report.gap_start_sec(i));
    right = max(report.flat_end_sec(i),report.gap_end_sec(i));
    % Several clinical interruptions can share one continuous trigger
    % segment. Never borrow evidence from beyond the neighboring outage.
    adjacent = accepted;
    if i>1
        adjacent = adjacent & t>=max(report.flat_end_sec(i-1),report.gap_end_sec(i-1));
    end
    if i<n
        adjacent = adjacent & t<min(report.flat_start_sec(i+1),report.gap_start_sec(i+1));
    end
    if continuity && nargin==2
        report.reference(i) = local_reference(before,fit,adjacent,left,right);
    end
    for pair = pairs'
        use = adjacent & before.pair==pair;
        a = flank(left-t,use & before.segment==report.before_segment(i), ...
            matched,residual,before.peak_r,limit);
        b = flank(t-right,use & before.segment==report.after_segment(i), ...
            matched,residual,before.peak_r,limit);
        change = b.center-a.center;
        if pair~=report.reference(i)
            if pair==fit.reference
                % Sparse primary observations cannot prove continuity,
                % but their measured delays must still agree with it.
                if (a.count && ~a.consistent_sign) || (b.count && ~b.consistent_sign) || ...
                        any([abs(a.center) abs(b.center) a.p95 b.p95 abs(change)]>limit) || ...
                        (nargin==2 && (a.count<a.tested || b.count<b.tested))
                    report.conflict_pair(i) = pair;
                    report.status(i) = "conflicting sparse reference";
                    break
                end
            end
            % A constant difference between leads cancels. A reliable
            % secondary comparison can still contradict the fitted shift.
            if a.stable && b.stable && abs(change)>limit
                report.conflict_pair(i) = pair;
                report.status(i) = "conflicting change in " + pair;
                break
            end
            continue
        end
        metrics(i,:) = [a.tested b.tested a.count b.count a.nearest b.nearest ...
            a.center b.center a.p95 b.p95 change];
        if ~a.covered || ~b.covered
            report.status(i) = "insufficient coverage";
        elseif ~a.consistent_sign || ~b.consistent_sign
            report.status(i) = "inconsistent local peak polarity";
        elseif max([abs(a.center) abs(b.center) a.p95 b.p95])>limit
            report.status(i) = "residual delay exceeds 15 ms";
        elseif abs(change)>limit
            report.status(i) = "residual change exceeds 15 ms";
        end
    end
    if report.status(i)~="verified" && isempty(failure)
        failure = MException('fit_physiology_alignment:RestartEvidence', ...
            'Clinical EDF outage at %.3f to %.3f s requires review. %s.', ...
            report.flat_start_sec(i),report.flat_end_sec(i),report.status(i));
    end
end
report = [report array2table(metrics,'VariableNames', ...
    {'tested_before','tested_after','matched_before','matched_after', ...
    'nearest_before_sec','nearest_after_sec','median_before_sec','median_after_sec', ...
    'p95_before_sec','p95_after_sec','residual_change_sec'})];
if ~isempty(failure) && nargout<2, throw(failure), end
end

function pair = local_reference(w,fit,accepted,left,right)
% Select by the original sampling coverage alone, before inspecting errors.
pair = fit.reference;
r = fit.restarts;
a = accepted & w.segment==r.before_segment & w.time_sec<left & w.time_sec>=left-1800;
b = accepted & w.segment==r.after_segment & w.time_sec>right & w.time_sec<=right+1800;
if nnz(a & w.pair==pair)>=5 && nnz(b & w.pair==pair)>=5, return, end
[names,order] = physiology_pairs();
for p = names(order)
    if ~ismember(p,fit.support), continue, end
    use = w.pair==p;
    if nnz(a & use)>=5 && nnz(b & use)>=5 && ...
            any(a & use & w.time_sec>=left-600) && any(b & use & w.time_sec<=right+600)
        pair = p;
        return
    end
end
end

function f = flank(distance,use,matched,residual,peak,limit)
tested = use & distance>0 & distance<=1800;
keep = tested & matched;
f = struct('tested',nnz(tested),'count',nnz(keep),'nearest',NaN, ...
    'center',NaN,'p95',NaN,'covered',false,'consistent_sign',false,'stable',false);
if ~f.count, return, end
f.nearest = min(distance(keep));
y = residual(keep);
f.center = median(y);
errors = sort(abs(y));
f.p95 = errors(ceil(0.95*f.count));
f.covered = f.count>=max(5,0.8*f.tested) && f.nearest<=600;
f.consistent_sign = abs(mean(sign(peak(keep))))>=0.8;
f.stable = f.covered && f.consistent_sign && ...
    nnz(abs(y-f.center)<=limit)>=0.8*f.count;
end
