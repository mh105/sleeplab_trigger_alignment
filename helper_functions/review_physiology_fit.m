function timing = review_physiology_fit(windows,timing,position)
%REVIEW_PHYSIOLOGY_FIT Classify comparisons and mark single-method holds.
% Run again if a constrained refit restores zero-shift outage boundaries.
[report,issue] = corroborate_physiology(windows,timing);
if ~isempty(issue) && nargin>=3 && ~isempty(position) && timing.reference~="ECG" && ...
        ~any(report.favors_ecg>=.5)
    q = validate_secondary_ecg(windows,timing,position,true);
    if ~isempty(q)
        q.original = report;
        timing.secondary_ecg = q;
        [report,issue] = corroborate_physiology(windows,timing);
    end
end
if ~isempty(issue)
    disp(report,false)
    throw(issue)
end
timing.corroboration = report;
timing.support = report.pair(ismember(report.role,["reference","agreeing fit"])).';
timing.partial_support = report.pair(report.role=="partial support").';
% Keep the candidate model for diagnostic plots even on a review hold.
% align_recordings enforces the hold before any HD data are resampled.
timing.review_required = false;
timing.review_reason = "";
timing.review_id = "";
if isscalar(timing.support) && (timing.reference=="ECG" || isempty(timing.partial_support))
    timing.review_required = true;
    timing.review_id = "fit_physiology_alignment:UncorroboratedTiming";
    if timing.reference=="ECG"
        timing.review_id = "fit_physiology_alignment:ECGOnlyReviewRequired";
    end
    timing.review_reason = "Only " + timing.reference + " has a validated recording-wide clock. " + ...
        "Insufficient corroboration for automatic alignment.";
end
if timing.review_required
    fprintf('  Ordinary windows require further corroboration. %s\n',timing.review_reason)
end
if any(report.role=="ECG bias")
    fprintf('  *** ECG disagrees with Mastoid. Shared EOG measurements favor Mastoid. ***\n')
end
end
