function [report,issue] = corroborate_physiology(w,fit,delivered)
%CORROBORATE_PHYSIOLOGY Check full models and same-window partial evidence.
% The fitted clock cancels from same-time differences. At delivery pass
% only observations confirmed against the original windows.
% Partial measurements can test a clock, but never contribute to its fit.
if nargin<3, delivered = false; end
issue = [];
pair = fit.pair_names(:);
ref = find(pair==fit.reference);
ecg = find(pair=="ECG");
n = numel(pair);
duration = diff(fit.usable_sec);
model = fit.pair_models_sec;
position = isfield(fit,'secondary_ecg') && fit.secondary_ecg.global_check;
position_corrected = position & pair=="ECG";
raw_drift_difference_ms = nan(n,1);
if position
    % Only the failed ECG comparison uses the held-out predictions.
    % Keep all other models, support requirements and raw delays intact.
    q = fit.secondary_ecg;
    % Column two is accumulated drift over the usable span. Preserve the
    % independent ECG estimate before substituting the diagnostic model.
    raw_drift_difference_ms(ecg) = 1000*(model(ecg,2)-model(ref,2));
    if ~isempty(q.model_sec), model(ecg,:) = q.model_sec; end
    use = w.pair=="ECG" & w.status=="accepted";
    w.delay_sec(use) = w.delay_sec(use)-expected_ecg_bias(fit,w(use,:));
end
knots = physiology_knots(fit,fit.usable_sec);
cuts = zeros(1,0);
if isfield(fit,'restarts') && ~isempty(fit.restarts)
    cuts = fit.restarts.gap_end_sec';
    knots = unique([knots(:);fit.restarts.gap_start_sec;cuts(:)]);
    model = [model fit.pair_restart_shifts_sec];
    if position && ~isempty(q.shifts_sec), model(ecg,3:end) = q.shifts_sec; end
end
% Every model includes the same ramps. Only baseline and steps differ.
profiles = model*[ones(numel(knots),1) (knots(:)-fit.usable_sec(1))/duration ...
    double(knots(:)>=cuts)]';
eligible = isfinite(model(:,1));
max_difference_ms = 1000*max(abs(profiles-profiles(ref,:)),[],2);
drift_difference_ms = 1000*(model(:,2)-model(ref,2));
role = repmat("unused",n,1);
role(eligible) = "agreeing fit";
role(ref) = "reference";
w = sortrows(w(w.status=="accepted" & isfinite(w.delay_sec) & ...
    isfinite(w.peak_r) & w.peak_r~=0,:),'time_sec');
if ~ismember('segment',w.Properties.VariableNames)
    w.segment = ones(height(w),1);
end
% Match on both coordinates. A missing comparison never becomes a vote.
key = [w.segment w.time_sec];
base = find(w.pair==fit.reference);
cardiac = find(w.pair=="ECG");
shared = zeros(n,1);
span_fraction = zeros(n,1);
bins = zeros(n,1);
median_abs_ms = nan(n,1);
within_limit = nan(n,1);
disagrees = false(n,1);
change_ms = nan(n,1);
triples = zeros(n,1);
favors_mastoid = nan(n,1);
favors_ecg = nan(n,1);
witness = false(n,1);
partial = false(n,1);
for i = 1:n
    rows = find(w.pair==pair(i));
    [~,a,b] = intersect(key(rows,:),key(base,:),'rows');
    idx = rows(a);
    shared(i) = numel(idx);
    if isempty(idx), continue, end
    delta = w.delay_sec(idx)-w.delay_sec(base(b));
    t = (w.time_sec(idx)-fit.usable_sec(1))/duration;
    [distributed,bins(i),span_fraction(i)] = spread(t);
    median_abs_ms(i) = 1000*median(abs(delta));
    within_limit(i) = mean(abs(delta)<=0.015);
    third = ceil(numel(t)/3);
    change_ms(i) = 1000*(median(delta(end-third+1:end))-median(delta(1:third)));
    % A failed stability, prediction or polarity test is not sparse support.
    if ~eligible(i) && fit.pair_status(i)~="insufficient coverage", continue, end
    if distributed && stable_sign(w(rows,:),pair(i)) && stable_sign(w(idx,:),pair(i)) && ...
            stable_sign(w(base(b),:),fit.reference)
        disagrees(i) = mean(sign(median(delta))*delta>0.015)>=0.8;
        % Require observations in every clinical era. Only count distances
        % between matched delays. Neither the row count nor a single cluster
        % of good windows establishes agreement over elapsed EDF time.
        eras = 1+sum(w.time_sec(idx)>=cuts,2);
        covered = all(accumarray(eras,1,[numel(cuts)+1 1])>=2);
        partial(i) = covered && within_limit(i)>=0.90 && abs(change_ms(i))<=10;
        if ~eligible(i) && partial(i)
            role(i) = "partial support";
        elseif ~eligible(i) && disagrees(i)
            role(i) = "conflict";
        end
    end
    if fit.reference~="Mastoid" || ~startsWith(pair(i),"EOG") || ~eligible(ecg)
        continue
    end
    % Compare the three original peak locations, never their fitted values.
    [~,a,c] = intersect(key(idx,:),key(cardiac,:),'rows');
    triples(i) = numel(a);
    if ~spread(t(a)) || ~stable_sign(w(rows,:),pair(i)) || ...
            ~stable_sign(w(idx(a),:),pair(i)) || ~stable_sign(w(cardiac(c),:),"ECG") || ...
            ~stable_sign(w(base(b(a)),:),"Mastoid")
        continue
    end
    mastoid_error = abs(delta(a));
    ecg_error = abs(w.delay_sec(idx(a))-w.delay_sec(cardiac(c)));
    favors_mastoid(i) = mean(mastoid_error+0.005<=ecg_error);
    favors_ecg(i) = mean(ecg_error+0.005<=mastoid_error);
    witness(i) = median(mastoid_error)<=0.0075 && favors_mastoid(i)>=0.80 && ...
        (eligible(i) || role(i)=="partial support");
end

% Preserve the normal pairwise limits, even when each model individually
% agrees with the primary. Never waive contradictory noncardiac clocks.
if ~agree(model,profiles,eligible)
    scalp = eligible & pair~="ECG";
    % A modest ECG projection bias can be set aside only when simultaneous
    % EOG observations consistently favor Mastoid. No exception for restart
    % shifts, divergent slopes, large offsets or opposite EOG evidence.
    if ~position && eligible(ecg) && fit.reference=="Mastoid" && any(witness) && ...
            isempty(cuts) && ~agree(model,profiles,[ref ecg]) && agree(model,profiles,scalp) && ...
            all(range(profiles(eligible,:),1)<=0.025) && range(model(eligible,2))<=0.015 && ...
            ~any(role=="conflict") && ~any(favors_ecg>=0.50)
        role(ecg) = "ECG bias";
    else
        role(eligible & pair~=fit.reference) = "conflict";
        issue = MException('fit_physiology_alignment:ConflictingEstimates', ...
            'Conflicting delays, drift or restart shifts across %s.',strjoin(pair(eligible),', '));
    end
end
role(disagrees & role=="agreeing fit") = "conflict";
if position
    % Calibration uses the scalp reference, so ECG cannot independently
    % confirm its absolute offset. Require a separately validated raw ECG
    % slope and recheck the shared windows on the delivered grid.
    if role(ecg)=="agreeing fit" && partial(ecg) && q.original.max_difference_ms(ecg)<=25 && ...
            abs(raw_drift_difference_ms(ecg))<=10 && consistent_ecg(w(cardiac,:),fit,cuts,delivered)
        role(ecg) = "partial support";
    elseif ismember(role(ecg),["agreeing fit","partial support"])
        role(ecg) = "position bias";
    else
        role(ecg) = "conflict";
    end
end
if isempty(issue) && any(role=="conflict")
    issue = MException('fit_physiology_alignment:ConflictingEstimates', ...
        '%s consistently disagrees with %s in shared windows.',strjoin(pair(role=="conflict"),', '),fit.reference);
end
report = table(pair,role,max_difference_ms,drift_difference_ms,shared,bins,span_fraction, ...
    median_abs_ms,within_limit,change_ms,triples,favors_mastoid,favors_ecg,witness, ...
    position_corrected,raw_drift_difference_ms);
end

function yes = consistent_ecg(w,fit,cuts,delivered)
% Brief conflicts can fall below p95. Require the corrected ECG to pass
% the regional test on its own, including times with no scalp measurement.
t = w.time_sec;
y = w.delay_sec;
if ~delivered, y = y-physiology_delay(fit,t); end
group = findgroups(w.segment,sum(t>=cuts,2));
yes = true;
for k = unique(group)'
    inside = group==k;
    [~,conflict] = check_physiology_span(t(inside),y(inside));
    if any(conflict)
        yes = false;
        return
    end
end
end

function yes = agree(model,profiles,rows)
yes = all(range(profiles(rows,:),1)<=0.015) && ...
    all(range(model(rows,3:end),1)<=0.015) && range(model(rows,2))<=0.010;
end

function [yes,bins,span] = spread(t)
bins = nnz(accumarray(min(10,1+floor(10*t)),1,[10 1])>=2);
span = max(t)-min(t);
yes = numel(t)>=10 && bins>=3 && span>=0.5;
end

function yes = stable_sign(w,pair)
if pair=="ECG"
    yes = sum(abs(accumarray(w.segment,sign(w.peak_r))))>=0.8*height(w);
else
    yes = abs(mean(sign(w.peak_r)))>=0.8;
end
end
