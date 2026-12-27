function issue = verify_wide_search(before,fit,candidate,confirmed)
%VERIFY_WIDE_SEARCH Check the proposed delay against new ordinary evidence.
% The discovery and confirmation windows cannot count toward this check.
% Require two full fits and verify their post-recovery windows again on
% actual delivered samples. The ordinary restart checks cover both flanks.
issue = [];
r = fit.restarts;
post = before.time_sec>=max(r.gap_end_sec,r.flat_end_sec) & ...
    before.segment==r.after_segment & ~ismember(before.local_sec,candidate.centers);
expected = physiology_delay(fit,before.time_sec);
use = post & before.status=="accepted";
bias = zeros(height(before),1);
if isfield(fit,'ecg_position') && isfield(fit.ecg_position,'refit') && fit.ecg_position.refit
    rows = use & before.pair=="ECG";
    bias(rows) = expected_ecg_bias(fit,before(rows,:));
end
qualifying = 0;
for pair = fit.support
    keep = use & before.pair==pair;
    err = before.delay_sec(keep)-expected(keep)-bias(keep);
    p95 = check_error(err);
    if p95>.015 || abs(median(expected(keep))+r.coarse_sec-candidate.delay_sec)>.100
        continue
    end
    if nargin==4
        % A different pair cannot replace a lost check at delivery.
        matched = keep & confirmed.status=="accepted";
        err = confirmed.delay_sec(matched)-bias(matched);
        p95 = check_error(err);
        if p95>.015, continue, end
    end
    fprintf('  Wide search verified with %d additional %s windows, p95 %.2f ms.\n', ...
        numel(err),pair,1000*p95)
    qualifying = qualifying+1;
end
if qualifying<2
    issue = MException('align_recordings:WideSearchReview', ...
        'Two validated methods must reproduce the proposed delay on additional post-outage windows.');
end
end

function p95 = check_error(err)
p95 = Inf;
if numel(err)<10 || any(~isfinite(err)), return, end
err = sort(abs(err));
p95 = err(ceil(.95*numel(err)));
end
