function [report,issue] = verify_sustained_drift(before,confirmed,fit)
%VERIFY_SUSTAINED_DRIFT Check delivery of each broad change on both witnesses.
% Use the original regular windows on the elapsed EDF clock. Reproduction
% error is the delivered delay minus the residual predicted from that same
% original measurement. This preserves a position-dependent ECG lead bias.
% No timing or position parameter is estimated from delivered samples.
report = table();
issue = [];
if ~isfield(fit,'sustained') || isempty(fit.sustained), return, end
keys = {'segment','pair','time_sec'};
assert(isequal(before(:,keys),confirmed(:,keys)), ...
    'verify_sustained_drift:WindowMismatch','Expected identical regular window grids.')
zones = fit.sustained;
index = repelem((1:height(zones))',2);
report = zones(index,{'segment','start_sec','end_sec','change_ms','pair'});
report.pair(2:2:end) = zones.witness;
report.status = repmat("verified",height(report),1);
metrics = nan(height(report),9);
tested = before.status=="accepted" & isfinite(before.delay_sec);
matched = tested & confirmed.status=="accepted" & isfinite(confirmed.delay_sec) & ...
    isfinite(confirmed.peak_r) & isfinite(before.peak_r) & ...
    before.peak_r~=0 & sign(confirmed.peak_r)==sign(before.peak_r);
expected = before.delay_sec-physiology_delay(fit,before.time_sec);
err = 1000*(confirmed.delay_sec-expected);
for k = 1:height(report)
    z = zones(index(k),:);
    t = before.time_sec;
    u = z.start_sec;
    v = z.end_sec;
    use = before.segment==z.segment & before.pair==report.pair(k) & ...
        t>=z.left_sec & t<=z.right_sec;
    % Only a final ramp has its right evidence limit at the ramp end.
    % Work in distance from the last trigger so the same checks apply to
    % both edges. Keep the error predictions on the original EDF clock.
    terminal = v==z.right_sec;
    if terminal
        t = v-t;
        v = v-u;
        u = 0;
    end
    spans = [t<u, t>=u & t<v, t>=v];
    n = sum(spans & (use & tested),1);
    keep = spans & (use & matched);
    count = sum(keep,1);
    inside = sort(t(keep(:,2)));
    % A long plateau cannot replace missing observations inside the ramp.
    covered = max(diff([u;inside;v]))<=.45*(v-u) && any(keep(:,3) & t<=v+600);
    if u==0
        % There is no outer flank at a recording edge. Keep the original
        % before/inside/after counts in the report, but test each half
        % separately. The recording edge can cost the first window.
        half = spans(:,2) & [t<v/2 t>=v/2];
        halves = half & (use & matched);
        eligible = use & tested & ~(confirmed.status=="edge" & t<=120);
        early = keep(:,2) & t<v/3;
        late = keep(:,2) & t>=2*v/3;
        covered = covered && all(count>=.8*max(n,[0 8 5])) && ...
            all(sum(halves,1)>=max(3,.8*sum(half & eligible,1))) && ...
            nnz(early)>=2 && nnz(late)>=2 && any(early & t<=600) && any(late & t>=v-600);
        keep = [halves keep(:,3)];
    else
        covered = covered && all(count>=.8*max(n,[5 8 5])) && any(keep(:,1) & t>=u-600);
    end
    center = nan(1,3);
    p95 = nan(1,3);
    for j = find(any(keep,1))
        errors = err(keep(:,j));
        center(j) = median(errors);
        values = sort(abs(errors));
        p95(j) = values(ceil(.95*numel(errors)));
    end
    change = center(3)-center(1);
    if u==0 && covered
        % An omitted ramp can end with a correct plateau after a step.
        % Compare the first third with both the last third and plateau.
        changes = [median(err(late)) center(3)]-median(err(early));
        [~,worst] = max(abs(changes));
        change = changes(worst);
    end
    if terminal
        % Export counts and signed changes in forward chronological order.
        n = fliplr(n);
        count = fliplr(count);
        change = -change;
    end
    metrics(k,:) = [n count max(p95) max(abs(center)) change];
    if ~covered
        report.status(k) = "insufficient evidence";
        id = 'InsufficientEvidence';
    % A missing small ramp can stay inside the ordinary 15 ms tolerance.
    % Check its signed increment independently of the overall offset.
    elseif abs(change)>min(5,abs(z.change_ms)/2)
        report.status(k) = "residual change";
        id = 'ResidualChange';
    elseif any(~isfinite(center)) || any(p95>15) || any(abs(center)>5)
        report.status(k) = "reproduction error";
        id = 'ResidualDelay';
    else
        continue
    end
    if isempty(issue)
        issue = MException(['verify_sustained_drift:' id], ...
            'Sustained drift %.1f to %.1f EDF s, %s delivery failed (%s).', ...
            z.start_sec,z.end_sec,report.pair(k),report.status(k));
    end
end
report = [report array2table(metrics,'VariableNames', ...
    {'tested_before','tested_inside','tested_after','matched_before','matched_inside', ...
    'matched_after','max_p95_ms','max_abs_median_ms','flank_error_ms'})];
if ~isempty(issue) && nargout<2, throw(issue), end
end
