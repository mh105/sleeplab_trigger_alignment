function [summary,issue,confirmed] = verify_boundary_drift(probe,after,zone,clock)
%VERIFY_BOUNDARY_DRIFT Check a rapid edge using the original matched times.
% Mirror the opening so the same tail, interior, knot and ordinary flank
% tests apply at either edge. Keep output times in segment coordinates.
before = probe.before;
width = probe.width_sec;
% A stable position may explain a fixed discrepancy between the fine ECG
% measurements and the refitted clock. It never alters the observed rate.
bias = 0;
if isfield(probe,'position_bias_sec'), bias = probe.position_bias_sec; end
after.delay_sec = after.delay_sec-bias;
reverse = probe.edge=="start";
oriented = zone;
if reverse
    pivot = probe.interval_sec(2);
    before.time_sec = pivot-before.time_sec;
    after.time_sec = pivot-after.time_sec;
    oriented = [pivot-zone(2) pivot -zone(3)];
end
% Beat tables omit the 60 s high-pass guard entirely. Fixed window
% tables carry an explicit "edge" status handled by verify_drift_zone.
if width<1
    before = before(before.time_sec<=oriented(2)-60,:);
end
% Apply the gap limit to the observable portion only. Still require five
% actual interior matches and coverage near the physical boundary.
[summary,issue,confirmed] = verify_drift_zone(before,after,oriented,width,true,60);
confirmed.raw_delay_sec = confirmed.delay_sec+bias;
summary.expected_bias_ms = repmat(1000*bias,height(summary),1);
if reverse
    summary = summary(end:-1:1,:);
    summary.region = ["head";"interior";"end";"after"];
    bounds = pivot-[summary.end_sec summary.start_sec];
    summary.start_sec = bounds(:,1);
    summary.end_sec = bounds(:,2);
    confirmed.time_sec = pivot-confirmed.time_sec;
    confirmed = sortrows(confirmed,'time_sec');
    % Use forward segment times, region names and signed flank change.
    if ~isempty(issue), issue = drift_zone_issue(summary,zone); end
end
% A short change omitted from the sample map could still pass the 15 ms
% test after filtering removes the first/last minute. Compare the actual
% delivered change with the predicted one on the very same observations.
summary.change_error_ms = nan(height(summary),1);
if ~isempty(issue), return, end
t = confirmed.time_sec;
in = t>=zone(1)+width/2 & t<=zone(2)-width/2;
t = t(in);
w = probe.before(probe.before.status=="accepted",:);
source = interp1(w.time_sec,1:height(w),t,'nearest','extrap');
err = confirmed.raw_delay_sec(in)-w.delay_sec(source)+physiology_delay(clock,t);
[a,b] = find(triu(true(numel(t)),1));
change = diff(zone(1:2))*median((err(b)-err(a))./(t(b)-t(a)));
summary.change_error_ms(summary.region=="interior") = 1000*change;
if ~isfinite(change) || abs(change)>min(.005,abs(zone(3))/2)
    summary.status(summary.region=="interior") = "residual change";
    issue = MException('verify_drift_zone:ResidualChange', ...
        'Rapid %s correction differs from the predicted change by %+.2f ms.', ...
        probe.edge,1000*change);
end
end
