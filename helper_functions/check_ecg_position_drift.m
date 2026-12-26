function [report,issue] = check_ecg_position_drift(fit)
%CHECK_ECG_POSITION_DRIFT Challenge an ECG slope with disjoint scalp blocks.
% This sensitivity test never changes a slope. Recenter on one half and
% score the other at the pooled block midpoints. A material discrepancy
% needs a clear preference for the original clock in both directions.
report = table();
issue = [];
difference = fit.ecg_position.drift_difference_sec;
if fit.reference~="ECG" || ~isfinite(difference) || abs(difference)<=.010, return, end
if isfield(fit,'pool')
    mid = mean(fit.usable_sec);
    for pair = fit.pool.support
        w = fit.pool.blocks;
        w = w(w.pair==pair & w.selected,:);
        early = w.end_sec<mid;
        late = w.start_sec>=mid;
        if min(nnz(early),nnz(late))<3, continue, end
        t = (w.start_sec+w.end_sec)/2;
        y = w.delay_ms;
        original = predict_half(y,early,late);
        alternative = predict_half(y-1000*difference*(t-mid)/diff(fit.usable_sec),early,late);
        row = table(pair,original(1),original(2),alternative(1),alternative(2), ...
            all(original+1<=alternative) && all(original<=15),'VariableNames', ...
            {'pair','early_ms','late_ms','alternative_early_ms','alternative_late_ms','supports_original'});
        report = [report;row]; %#ok<AGROW>
    end
end
if isempty(report) || ~all(report.supports_original)
    issue = MException('align_recordings:ECGPositionDriftReview', ...
        ['Within-position ECG drift differs by %+.2f ms over usable time. ' ...
         'Withheld scalp blocks do not clearly favor the original slope. Review required.'], ...
        1000*difference);
end
end

function error_ms = predict_half(y,early,late)
error_ms = [median(abs(y(early)-median(y(late)))) median(abs(y(late)-median(y(early))))];
end
