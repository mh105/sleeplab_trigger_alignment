function [report,failure] = verify_auxiliary_continuity(before,timing,outages,confirmed)
%VERIFY_AUXILIARY_CONTINUITY Check the trigger correction without refitting it.
% Times are in EDF seconds from the first matched pulse. BEFORE contains
% regular windows on the corrected trigger clock. At delivery, CONFIRMED
% contains the corresponding residuals measured on the resampled signals.
% A stable local contradiction vetoes export. Missing local evidence leaves
% the trigger correction subject to the usual recording-wide checks.
% MATCHED_* and MEDIAN_* summarize CHECKED_PAIR (the conflicting pair,
% first corroborating pair or, in the absence of either, the reference).
report = outages;
failure = [];
if isempty(outages), return, end
n = height(outages);
report.status = repmat("trigger only",n,1);
report.corroborating_pairs = strings(n,1);
report.conflict_pair = strings(n,1);
report.checked_pair = strings(n,1);
report.check_start_sec = max(0,outages.gap_start_sec-1800);
report.check_end_sec = outages.gap_end_sec+1800;
metrics = nan(n,7);
t = before.time_sec;
tested = before.status=="accepted" & isfinite(before.delay_sec) & ...
    isfinite(before.peak_r) & before.peak_r~=0;
matched = tested;
if nargin==4
    if ~isequal(t,confirmed.time_sec) || ~isequal(before.segment,confirmed.segment) || ...
            ~isequal(before.pair,confirmed.pair)
        report.status(:) = "window mismatch";
        failure = MException('verify_auxiliary_continuity:WindowMismatch', ...
            'Auxiliary outage checks require identical times, segments and pairs.');
        if nargout<2, throw(failure), end
        return
    end
    matched = matched & confirmed.status=="accepted" & isfinite(confirmed.peak_r) & ...
        sign(confirmed.peak_r)==sign(before.peak_r);
    residual = confirmed.delay_sec;
else
    residual = before.delay_sec-physiology_delay(timing,t);
end
matched = matched & isfinite(residual);
% Check the recording reference first. When it lacks local support,
% report the highest-priority corroborating pair and still test the rest.
[names,priority] = physiology_pairs();
pairs = unique([string(timing.reference);names(priority).';before.pair],'stable');
starts = outages.gap_start_sec;
stops = outages.gap_end_sec;
if isfield(timing,'restarts') && ~isempty(timing.restarts)
    r = timing.restarts;
    starts = [starts;min(r.gap_start_sec,r.flat_start_sec)];
    stops = [stops;max(r.gap_end_sec,r.flat_end_sec)];
end
limit = 0.015;
for i=1:n
    left = outages.gap_start_sec(i);
    right = outages.gap_end_sec(i);
    % Never borrow evidence beyond a neighboring clock discontinuity.
    lo = max([report.check_start_sec(i);stops(stops<=left)]);
    hi = min([report.check_end_sec(i);starts(starts>=right)]);
    report.check_start_sec(i) = lo;
    report.check_end_sec(i) = hi;
    adjacent = before.segment==outages.segment(i) & t>=lo & t<=hi;
    spans = [t<left, t>=left & t<right, t>=right];
    supports = strings(0,1);
    for pair=pairs'
        use = adjacent & before.pair==pair & tested;
        count = zeros(1,3);
        center = nan(1,3);
        stable = false(1,3);
        for j=1:3
            rows = use & spans(:,j);
            keep = rows & matched;
            count(j) = nnz(keep);
            if ~count(j), continue, end
            y = residual(keep);
            center(j) = median(y);
            % Require the same local quality as a restart flank. An
            % interval between pulses may contain only two windows.
            if j==2
                covered = count(j)>=2 && (count(j)>2 || max(y)-min(y)<=limit);
            else
                covered = count(j)>=5 && any(t(keep)>=left-600 & t(keep)<=right+600);
            end
            stable(j) = covered && count(j)>=0.8*nnz(rows) && ...
                abs(mean(sign(before.peak_r(keep))))>=0.8 && ...
                nnz(abs(y-center(j))<=limit)>=0.8*count(j);
        end
        % Compare a pair only with itself so any fixed lead bias cancels.
        % A single peak inside the gap can neither confirm nor veto timing.
        change = max(center(stable))-min(center(stable));
        conflict = nnz(stable)>=2 && change>limit;
        if pair==timing.reference || (isempty(supports) && stable(1) && stable(3)) || conflict
            report.checked_pair(i) = pair;
            metrics(i,:) = [count center center(3)-center(1)];
        end
        if conflict
            report.status(i) = "conflict";
            report.conflict_pair(i) = pair;
            if isempty(failure)
                failure = MException('verify_auxiliary_continuity:InconsistentTiming', ...
                    ['Auxiliary trigger gap %.3f to %.3f s has a %.1f ms change in ' ...
                    'stable %s residuals after correction (limit 15 ms).'], ...
                    left,right,1000*change,pair);
            end
            break
        elseif stable(1) && stable(3)
            supports(end+1,1) = pair; %#ok<AGROW>
            report.status(i) = "corroborated";
        end
    end
    if ~isempty(supports), report.corroborating_pairs(i) = strjoin(supports,', '); end
end
report = [report array2table(metrics,'VariableNames', ...
    {'matched_before','matched_inside','matched_after','median_before_sec', ...
    'median_inside_sec','median_after_sec','residual_change_sec'})];
if ~isempty(failure) && nargout<2, throw(failure), end
end
