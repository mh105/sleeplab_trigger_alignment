function [check,reason] = check_secondary_drift(probes,k,c,windows,fit,w,residual)
%CHECK_SECONDARY_DRIFT Test a secondary-only peak against withheld timing.
% This is a diagnostic prediction. The original sampling clock stays fixed.
check = [];
reason = "";
p = probes{k};
if ~isfield(fit,'trigger_mode') || fit.trigger_mode~="continuous" || ...
        c.pair==fit.reference || ~ismember(c.pair,fit.support) || numel(fit.support)<3 || ...
        ~isfield(p,'regular_width_sec') || ~isfield(p,'windows10') || ~isfield(p,'windows20')
    return
end
origin = w.time_sec(1)-w.local_sec(1);
limits = fit.usable_sec-origin;
if isfield(p,'clinical_interval_sec')
    limits = p.clinical_interval_sec;
end
span = [max(limits(1),c.center_sec-480) min(limits(2),c.center_sec+480)];
interval = disputed_interval(probes,c,windows,fit,span,limits);
guard = p.regular_width_sec/2+3;
omit = windows.segment==c.segment & windows.local_sec>=interval(1)-guard & ...
    windows.local_sec<interval(2)+guard;
[expected,reason] = secondary_prediction(windows(~omit,:),fit,c.pair,w.time_sec);
if isempty(expected), return, end
adjusted = residual-expected;
left = w.local_sec<c.center_sec-180;
right = w.local_sec>=c.center_sec+180;
flank = median(adjusted(right))-median(adjusted(left));
if any(~isfinite(adjusted) | abs(adjusted)>0.015) || abs(flank)>0.015
    reason = "Held-out "+c.pair+" prediction or flank change exceeds 15 ms";
    return
end
peaks = w.local_sec(abs(residual)>0.015);
direction = sign(residual(abs(residual)>0.015));
regular = windows(windows.segment==c.segment & windows.local_sec>=span(1) & ...
    windows.local_sec<span(2),:);
regular.time_sec = regular.local_sec;
grids = {regular,p.windows10,p.windows20};
widths = [p.regular_width_sec 10 20];
witnesses = strings(1,0);
fine_width = zeros(1,0);
[names,priority] = physiology_pairs();
others = names(priority);
for pair = others(ismember(others,fit.support) & others~=c.pair)
    if pair=="ECG" && (~isfield(p,'polarity') || p.polarity==0), continue, end
    covered = false(1,3);
    for g = 1:3
        b = grids{g};
        use = b.pair==pair & b.status=="accepted" & b.time_sec>=span(1) & b.time_sec<span(2);
        t = b.time_sec(use);
        r = b.delay_sec(use)-physiology_delay(fit,origin+t);
        [covered(g),conflict] = local_evidence(t,r,sign(b.peak_r(use)), ...
            c.center_sec,span,peaks,direction,widths(g),g==1);
        if conflict
            reason = "Contradictory local timing from "+pair;
            return
        end
    end
    if covered(1) && any(covered(2:3))
        witnesses(end+1) = pair; %#ok<AGROW>
        fine_width(end+1) = widths(1+find(covered(2:3),1)); %#ok<AGROW>
    end
end
if ~ismember(fit.reference,witnesses) || numel(witnesses)<2
    reason = "Insufficient local support for the primary clock";
    return
end
check = struct('interval_sec',interval,'expected_sec',expected,'max_abs_sec',max(abs(adjusted)), ...
    'flank_sec',flank,'witnesses',witnesses,'fine_width_sec',fine_width);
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
    evalc('held = fit_physiology_alignment(training,fit.usable_sec(2),[],fit.usable_sec,fit.zones,restarts);');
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
    covered = covered && nnz(near)>=1+~regular;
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
