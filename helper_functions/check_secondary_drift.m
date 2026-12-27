function [check,reason] = check_secondary_drift(probes,k,c,windows,fit,w,residual,confirmed,matched,prior,position_bias)
%CHECK_SECONDARY_DRIFT Test a secondary-only peak against withheld timing.
% This is a diagnostic prediction. The original sampling clock stays fixed.
check = [];
reason = "";
delivery = nargin>=8 && ~isempty(confirmed);
position = nargin>=11;
p = probes{k};
if ~isfield(fit,'trigger_mode') || fit.trigger_mode~="continuous" || ...
        c.pair==fit.reference || (~position && (~ismember(c.pair,fit.support) || numel(fit.support)<3)) || ...
        ~isfield(p,'regular_width_sec') || ~isfield(p,'windows10') || ~isfield(p,'windows20')
    return
end
reliable = [fit.support(:);fit.partial_support(:)];
% A position-calibrated ECG supports recording-wide timing only. Its
% unadjusted fine-grid peaks cannot adjudicate a different local dispute.
if isfield(fit,'secondary_ecg') && fit.secondary_ecg.global_check
    reliable(reliable=="ECG") = [];
end
if isfield(p,'contrasts') && any(p.contrasts.pair~=c.pair & ...
        ismember(p.contrasts.pair,reliable) & sign(p.contrasts.contrast_sec)==sign(c.contrast_sec))
    reason = "Another comparison proposed the same local change";
    return
end
origin = w.time_sec(1)-w.local_sec(1);
limits = fit.usable_sec-origin;
if isfield(p,'clinical_interval_sec')
    limits = p.clinical_interval_sec;
end
span = [max(limits(1),c.center_sec-480) min(limits(2),c.center_sec+480)];
disputed = abs(residual(:,1))>0.015;
if delivery
    % Both columns are relative to the applied clock. Never refit the
    % secondary prediction or discard a peak which forced the exception.
    if any(disputed & ~matched) || ~isequal(prior.time_sec,w.time_sec)
        reason = "Original disputed windows no longer confirmed";
        return
    end
    if any(abs(residual(disputed,2)-residual(disputed,1))>0.015)
        reason = "Disputed peak changed by over 15 ms after resampling";
        return
    end
    if any(matched & ~disputed & abs(residual(:,2))>0.015)
        reason = "New secondary residual exceeds 15 ms after resampling";
        return
    end
    interval = prior.interval_sec;
    expected = prior.expected_sec;
elseif position
    % These predictions already excluded every ECG proposal and its
    % filter margin, as well as the test episode and recording tenth.
    interval = span;
    expected = position_bias;
else
    interval = disputed_interval(probes,c,windows,fit,span,limits);
    guard = p.regular_width_sec/2+3;
    omit = windows.segment==c.segment & windows.local_sec>=interval(1)-guard & ...
        windows.local_sec<interval(2)+guard;
    [expected,reason] = secondary_prediction(windows(~omit,:),fit,c.pair,w.time_sec);
    if isempty(expected), return, end
    matched = true(height(w),1);
end
adjusted = residual(matched,:)-expected(matched);
left = w.local_sec(matched)<c.center_sec-180;
right = w.local_sec(matched)>=c.center_sec+180;
flank = median(adjusted(right,:),1)-median(adjusted(left,:),1);
if any(~isfinite(adjusted),'all') || any(abs(flank)>0.015)
    reason = "Held-out "+c.pair+" prediction or flank change exceeds 15 ms";
    return
end
% Only a short, isolated E1-M2 excursion can exceed its own prediction.
% Preserve the prediction, both flank tests and the applied clock. Never
% extend the exception to a new center or introduce it at delivery.
over = abs(adjusted)>0.015;
m2_warning = any(over(:,1));
if any(over(:,end) & ~over(:,1)) || (m2_warning && delivery && ...
        (~isfield(prior,'m2_warning') || ~prior.m2_warning))
    reason = "New held-out peak exceeds 15 ms after resampling";
    return
end
direct = table();
if m2_warning
    at = find(disputed(matched));
    t = w.local_sec(matched);
    if c.pair~="EOG_M2" || fit.reference~="Mastoid" || ...
            any(over(:,1) & ~disputed(matched)) || any(diff(at)~=1) || ...
            at(1)==1 || at(end)==numel(t) || t(at(end)+1)-t(at(1)-1)>180
        reason = "Held-out "+c.pair+" prediction exceeds 15 ms";
        return
    end
    direct = table(w.time_sec(disputed),'VariableNames',{'time_sec'});
end
peaks = w.local_sec(disputed);
direction = sign(residual(disputed,1));
rows = windows.segment==c.segment & windows.local_sec>=span(1) & windows.local_sec<span(2);
regular = windows(rows,:);
regular.time_sec = regular.local_sec;
grids = {regular,p.windows10,p.windows20};
widths = [p.regular_width_sec 10 20];
if delivery
    if ~isfield(p,'after10') || ~isfield(p,'after20')
        reason = "Missing short-window verification for secondary drift";
        return
    end
    delivered = confirmed(rows,:);
    delivered.time_sec = delivered.local_sec;
    after = {delivered,p.after10,p.after20};
    for g = 1:3
        assert(isequal(grids{g}.time_sec,after{g}.time_sec) && isequal(grids{g}.pair,after{g}.pair), ...
            'verify_retained_drift:WindowMismatch','Secondary drift verification grids differ.')
    end
end
witnesses = strings(1,0);
fine_width = zeros(1,0);
[names,priority] = physiology_pairs();
others = names(priority);
for pair = others(ismember(others,reliable) & others~=c.pair)
    if pair=="ECG" && (~isfield(p,'polarity') || p.polarity==0), continue, end
    covered = false(1,3);
    regular_sign = NaN;
    for g = 1:3
        b = grids{g};
        use = b.pair==pair & b.status=="accepted" & b.time_sec>=span(1) & b.time_sec<span(2);
        count = nnz(use);
        if delivery
            a = after{g};
            use = use & a.status=="accepted" & sign(a.peak_r)==sign(b.peak_r);
            r = a.delay_sec(use);
        else
            r = b.delay_sec(use)-physiology_delay(fit,origin+b.time_sec(use));
        end
        t = b.time_sec(use);
        polarity = sign(b.peak_r(use));
        [covered(g),conflict] = local_evidence(t,r,polarity, ...
            c.center_sec,span,peaks,direction,widths(g),g==1);
        if m2_warning && g==1 && ismember(pair,fit.support)
            % ECG may be sparse between peaks. Require the locked sign
            % and a direct observation at every disputed regular center.
            [found,i] = ismember(peaks,t);
            if all(found) && (pair~="ECG" || all(polarity(i)==p.polarity))
                direct.(pair) = r(i);
            end
        end
        if g==1 && covered(g), regular_sign = polarity(1); end
        covered(g) = covered(g) && nnz(use)>=0.8*count && polarity(1)==regular_sign;
        if position && g==1 && pair==fit.reference
            % Both peaks must agree with each other at each disputed
            % center, even if both fall just inside the clock tolerance.
            [found,i] = ismember(peaks,t);
            if ~all(found) || any(abs(residual(disputed,end)-expected(disputed)-r(i))>.015)
                reason = "Missing or contradictory scalp timing at a disputed ECG peak";
                return
            end
        end
        if conflict
            reason = "Contradictory local timing from "+pair;
            return
        end
    end
    if delivery
        % A different method or newly available time scale cannot take
        % over for a lost witness. Still check other grids for conflict.
        idx = find(prior.witnesses==pair,1);
        if isempty(idx), continue, end
        covered(2:3) = covered(2:3) & widths(2:3)==prior.fine_width_sec(idx);
    end
    % Partial evidence can contradict but cannot authorize this exception.
    if ismember(pair,fit.support) && covered(1) && any(covered(2:3))
        witnesses(end+1) = pair; %#ok<AGROW>
        fine_width(end+1) = widths(1+find(covered(2:3),1)); %#ok<AGROW>
    end
end
% A repeated position supplies a separate prediction of ECG bias.
% The original full scalp reference must still agree on both time scales.
if ~ismember(fit.reference,witnesses) || (~position && numel(witnesses)<2) || ...
        (delivery && ~isequal(witnesses,prior.witnesses))
    reason = "Insufficient local support for the primary clock";
    return
end
if m2_warning
    pairs = ["Mastoid" "EOG_bipolar" "ECG"];
    if ~all(ismember(pairs(1:2),witnesses)) || ...
            ~all(ismember(pairs,string(direct.Properties.VariableNames)))
        reason = "Missing Mastoid, bipolar EOG or ECG support at an EOG_M2 peak";
        return
    end
    delays = direct{:,pairs};
    if any(max(delays,[],2)-min(delays,[],2)>0.015)
        reason = "Mastoid, bipolar EOG and ECG disagree at an EOG_M2 peak";
        return
    end
    if delivery && (~isequal(direct.time_sec,prior.peak_support_sec.time_sec) || ...
            any(abs(delays-prior.peak_support_sec{:,pairs})>0.015,'all'))
        reason = "Supporting measurements changed at an EOG_M2 peak after resampling";
        return
    end
end
check = struct('interval_sec',interval,'time_sec',w.time_sec,'expected_sec',expected, ...
    'max_abs_sec',max(abs(adjusted),[],1), ...
    'flank_sec',flank,'witnesses',witnesses,'fine_width_sec',fine_width, ...
    'm2_warning',m2_warning,'peak_support_sec',direct);
end

function interval = disputed_interval(probes,c,windows,fit,interval,limits)
% A single excursion can trigger both a falling and a rising contrast.
% Remove the entire connected set of failed neighborhoods for this pair.
same = windows.segment==c.segment & windows.pair==c.pair & windows.status=="accepted" & ...
    windows.local_sec>=limits(1) & windows.local_sec<limits(2);
bad = abs(windows.delay_sec(same)-physiology_delay(fit,windows.time_sec(same)))>0.015;
t = windows.local_sec(same);
centers = [];
for k = 1:numel(probes)
    p = probes{k};
    if p.status~="review" || p.candidate.segment~=c.segment, continue, end
    group = p.candidate;
    if isfield(p,'contrasts'), group = p.contrasts; end
    centers = [centers;group.center_sec(group.pair==c.pair)]; %#ok<AGROW>
end
centers = centers(centers>=limits(1) & centers<limits(2));
centers = centers(any(t(bad)>=centers'-480 & t(bad)<centers'+480,1));
while ~isempty(centers)
    overlap = centers-480<interval(2) & centers+480>interval(1);
    if ~any(overlap), break, end
    interval = [min(interval(1),min(centers(overlap))-480) ...
        max(interval(2),max(centers(overlap))+480)];
    centers(overlap) = [];
end
interval = [max(limits(1),interval(1)) min(limits(2),interval(2))];
end

function [expected,reason] = secondary_prediction(training,fit,pair,t)
% Reuse ordinary eligibility, stability, agreement and prediction checks.
% Only restart shifts already fitted as nonzero are free parameters.
expected = [];
reason = "Insufficient held-out support for "+pair;
restarts = table();
if isfield(fit,'restarts') && ~isempty(fit.restarts)
    restarts = fit.restarts(fit.restarts.shift_sec~=0,:);
end
try
    % Suppress the diagnostic refit's selection log to avoid reporting a
    % second sampling clock. Only the original fit is used for resampling.
    refit = @() fit_physiology_alignment(training,fit.usable_sec(2),[],fit.usable_sec,fit.zones,restarts); %#ok<NASGU>
    [~,held] = evalc('refit()');
catch exception
    if ~startsWith(exception.identifier,'fit_physiology_alignment:'), rethrow(exception), end
    reason = "Held-out fit failed. "+string(exception.message);
    return
end
if ~all(ismember([fit.reference pair],held.support)), return, end
idx = held.pair_names==pair;
line = held.pair_models_sec(idx,:);
held.drift_sec_per_sec = line(2)/diff(fit.usable_sec);
held.offset_sec = line(1)-held.drift_sec_per_sec*fit.usable_sec(1);
if ~isempty(restarts), held.restarts.shift_sec = held.pair_restart_shifts_sec(idx,:)'; end
% Expected residual of this comparison after applying the common clock.
expected = physiology_delay(held,t)-physiology_delay(fit,t);
if any(abs(expected)>0.015)
    expected = [];
    reason = "Held-out prediction disagrees with the primary clock";
else
    reason = "";
end
end

function [ok,conflict] = local_evidence(t,r,polarity,center,span,peaks,direction,width,regular)
% Test every available grid for contradictions, even one too sparse to
% establish support. An 8 ms co-occurring change is the ordinary scan floor.
ok = false;
conflict = any(~isfinite(r) | abs(r)>0.015);
if conflict || isempty(t), return, end
left = t<center-180;
right = t>=center+180;
if min(nnz(left),nnz(right))>=3 && abs(median(r(right))-median(r(left)))>0.015
    conflict = true;
    return
end
covered = true;
for i = 1:numel(peaks)
    if regular
        near = t==peaks(i);
    else
        near = abs(t-peaks(i))<=30;
    end
    covered = covered && (nnz(near)>=2 || (regular && any(near)));
    opposite = left;
    if peaks(i)<center, opposite = right; end
    if any(near) && nnz(opposite)>=3 && ...
            direction(i)*(median(r(near))-median(r(opposite)))>=0.008
        conflict = true;
        return
    end
end
if ~covered || any(polarity~=polarity(1)) || abs(polarity(1))~=1 || ...
        min([nnz(left) nnz(right) nnz(~left & ~right)])<3 || any(diff(t)<=0)
    return
end
if regular
    ok = max(diff(t))<=180;
else
    ok = numel(t)*width>=0.8*diff(span) && max(diff([span(1);t;span(2)]))<=60;
end
end
