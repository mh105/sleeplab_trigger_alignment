function failure = drift_zone_issue(summary,zone)
%DRIFT_ZONE_ISSUE Report local verification failures in forward time.
% A missing small correction can leave a sustained change below 15 ms.
% Compare two-minute flank medians against the 5 ms local stability budget.
failure = [];
missing = summary.status=="insufficient evidence";
bad = summary.status=="residual delay";
change = summary.median_sec(end)-summary.median_sec(1);
if any(missing)
    failure = MException('verify_drift_zone:InsufficientEvidence', ...
        'Zone %.2f–%.2f s lacks confirmed observations in %s.', ...
        zone(1),zone(2),strjoin(summary.region(missing),', '));
elseif any(bad)
    failure = MException('verify_drift_zone:ResidualDelay', ...
        'Zone %.2f–%.2f s exceeds the delivered delay limits in %s.', ...
        zone(1),zone(2),strjoin(summary.region(bad),', '));
elseif abs(change)>0.005
    failure = MException('verify_drift_zone:ResidualChange', ...
        'Zone %.2f–%.2f s retains a %+.2f ms change between flanks.', ...
        zone(1),zone(2),1000*change);
end
end
