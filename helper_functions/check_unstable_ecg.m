function checks = check_unstable_ecg(w,fit,at,delivered,prior)
%CHECK_UNSTABLE_ECG Can local observations resolve rejected ECG conflicts?
% Only called for unstable ECG polarity with a continuous mastoid clock.
% Weak full-search peaks can check an existing correction but cannot create
% a fit, establish corroboration, or change any measured delay or status.
at = at(:);
n = numel(at);
checks = table(at,zeros(n,1),strings(n,1),zeros(n,1),zeros(n,1), ...
    nan(n,1),false(n,1),'VariableNames',{'time_sec','segment','witness', ...
    'mastoid_count','eog_count','nearest_joint_sec','supported'});
if fit.review_required || ~all(ismember({'peak_r','competitor','nearby_peak'},w.Properties.VariableNames))
    return
end
eyes = supporting_eog(fit.corroboration);
original = w;
if delivered
    if isempty(prior), return, end
    original = prior.windows;
    eyes = intersect(eyes,supporting_eog(prior.corroboration),'stable');
    assert(isequal(w.time_sec,original.time_sec) && isequal(w.segment,original.segment) && ...
        isequal(w.pair,original.pair),'check_unstable_ecg:WindowMismatch', ...
        'Local ECG checks require the original measurement grid.')
end
if isempty(eyes), return, end

% Use only isolated peaks of the original polarity. Reapply both ambiguity
% tests because the normal measurement pass labels weak peaks first.
usable = isolated(original);
residual = original.delay_sec-physiology_delay(fit,original.time_sec);
consistent = abs(residual)<=.015;
if delivered
    usable = usable & isolated(w) & sign(w.peak_r)==sign(original.peak_r);
    consistent = consistent & abs(w.delay_sec)<=.015;
end
for p = ["Mastoid" eyes(:)']
    rows = original.pair==p;
    polarity = sign(sum(sign(original.peak_r(rows & original.status=="accepted"))));
    consistent(rows) = consistent(rows) & sign(original.peak_r(rows))==polarity;
end

% Compare within the same trigger segment and clinical era. Never use a
% good part of the recording to clear an unsupported distant conflict.
era = zeros(height(w),1);
if isfield(fit,'restarts') && ~isempty(fit.restarts)
    era = sum(w.time_sec>=fit.restarts.gap_end_sec',2);
end
for k = 1:n
    i = find(w.time_sec==at(k) & w.pair=="ECG",1);
    if isempty(i), continue, end
    checks.segment(k) = w.segment(i);
    segment = w.segment==w.segment(i);
    ecg = segment & original.pair=="ECG" & original.status=="accepted";
    if ~any(ecg) || abs(mean(sign(original.peak_r(ecg))))>=.8
        % Another segment's polarity failure cannot excuse this one.
        continue
    end
    candidates = eyes;
    if delivered && ~isempty(prior.checks)
        j = find(prior.checks.time_sec==at(k),1);
        if ~isempty(j)
            candidates = eyes(eyes==prior.checks.witness(j));
        end
    end
    local = segment & era==era(i) & abs(w.time_sec-at(k))<=300 & usable;
    mastoid = local & w.pair=="Mastoid";
    mt = unique(w.time_sec(mastoid));
    checks.mastoid_count(k) = numel(mt);
    for p = candidates(:)'
        eye = local & w.pair==p;
        et = unique(w.time_sec(eye));
        checks.witness(k) = p;
        checks.eog_count(k) = numel(et);
        joint = intersect(mt,et);
        checks.nearest_joint_sec(k) = min([Inf;abs(joint-at(k))]);
        if min(numel(mt),numel(et))>=3 && checks.nearest_joint_sec(k)<=180 && ...
                all(consistent(mastoid | eye))
            checks.supported(k) = true;
            break
        end
    end
end
end

function pairs = supporting_eog(report)
pairs = report.pair(startsWith(report.pair,"EOG") & ...
    ismember(report.role,["agreeing fit","partial support"]));
end

function ok = isolated(w)
peak = abs(w.peak_r);
ok = w.status=="accepted" | (w.status=="weak" & peak>=.08 & ...
    peak>=1.5*w.competitor & w.nearby_peak<.90*peak);
end
