function probe = select_drift_evidence(probe)
%SELECT_DRIFT_EVIDENCE Resolve one local change without averaging modalities.
% Use the recording-wide pair preference among locally supported changes.
% For each pair try the finest resolution first, including individual QRS
% for ECG. All other measurements can still contradict the selected model.
[names,priority] = physiology_pairs();
boundary = isfield(probe,'edge');
pairs = ["ECG" names names];
widths = [0.25 10*ones(size(names)) 20*ones(size(names))];
measurements = cell(size(pairs));
results = cell(size(pairs));
for i = 1:numel(pairs)
    if widths(i)<1
        w = probe.beats;
    else
        w = probe.("windows"+widths(i));
        w = w(w.pair==pairs(i),:);
    end
    measurements{i} = w;
    accepted = w.status=="accepted";
    if boundary
        model = boundary_fit(w.time_sec(accepted),w.delay_sec(accepted),widths(i),probe);
    else
        model = fit_drift_zone(w.time_sec(accepted),w.delay_sec(accepted),widths(i));
    end
    if any(accepted) && abs(mean(sign(w.peak_r(accepted))))<0.8
        model.status = "review";
        model.reason = "Inconsistent polarity in local observations";
        model.corroboration_only = false;
    end
    if ~boundary && model.status=="linear"
        t = w.time_sec(accepted)-probe.candidate.center_sec;
        if nnz(t < -180)<4 || nnz(t>180)<4 || ...
                max(diff([-180;t(abs(t)<180);180]))>90
            model.status = "review";
            model.reason = "Insufficient coverage to dismiss the original contrast";
        end
    end
    results{i} = model;
end
models = [results{:}];
probe.models = models;
probe.widths = widths;
probe.pairs = pairs;
status = [models.status];
for preferred = names(priority)
    idx = find(pairs==preferred & status=="accepted",1);
    if ~isempty(idx), break, end
end
if isempty(idx)
    % The edge scan is unconditional. Only a supported change creates
    % a probe. The ordinary scan still sees every unexplained contrast.
    if boundary, probe = []; return, end
    % If every informative measurement of the proposing pair is ordinary
    % drift, retain the original path. Insufficient local data never votes.
    possible = pairs==probe.candidate.pair;
    idx = find(possible & status=="linear",1);
    if isempty(idx)
        idx = find(possible & isfinite(arrayfun(@(m)m.zone(3),models)),1);
        if isempty(idx), idx = find(possible,1); end
    end
end
probe.pair = pairs(idx);
probe.width_sec = widths(idx);
probe.before = measurements{idx};
probe.fit = models(idx);
probe.status = probe.fit.status;
probe.reason = probe.fit.reason;
probe.corroborating_pairs = strings(0,1);
% Only an unsupported proposal can be considered for the bounded ordinary
% clock check. Never waive disagreements involving a credible local fit.
probe.allow_retention = probe.status=="review" && ~any(status=="accepted");
if probe.status=="review", return, end
z = probe.fit.zone;
if boundary
    probe.candidate.pair = probe.pair;
    probe.candidate.center_sec = mean(z(1:2));
    probe.candidate.contrast_sec = z(3);
    % High-pass delivery excludes one minute at the true endpoint. An
    % unobservable change must go to review before resampling.
    t = probe.before.time_sec(probe.before.status=="accepted");
    if probe.edge=="start", t = z(2)-t; else, t = t-z(1); end
    if nnz(t>=probe.width_sec/2 & t<=diff(z(1:2))-60-3-probe.width_sec/2)<5
        probe.status = "review";
        probe.reason = "Insufficient interior evidence beyond the delivery filter guard";
        return
    end
elseif probe.status=="accepted" && (sign(z(3))~=sign(probe.candidate.contrast_sec) || ...
        abs(mean(z(1:2))-probe.candidate.center_sec)>300 || ...
        abs(z(3)-probe.candidate.contrast_sec)>max(0.005,abs(z(3))/2))
    probe.status = "review";
    probe.reason = "Refined change does not explain the original contrast";
    return
end

for i = 1:numel(models)
    if i==idx, continue, end
    other = models(i);
    % Different pairs may share a source (Mastoid and ECG both use Lm-Rm).
    % Record corroboration by pair, counting each at most once.
    different_pair = pairs(i)~=probe.pair;
    supports = false;
    if other.status=="accepted" || (probe.status=="accepted" && other.corroboration_only)
        % Compare corrections at every change in slope. Small pair-specific
        % offsets are permitted, a different signed increment is not.
        knots = unique([z(1:2),other.zone(1:2)]);
        change = @(a) a(3)*min(1,max(0,(knots-a(1))/(a(2)-a(1))));
        conflict = sign(z(3))~=sign(other.zone(3)) || ...
            max(abs(change(z)-change(other.zone)))>0.005;
        supports = ~conflict;
    elseif boundary
        conflict = boundary_conflict(measurements{i},widths(i),probe.fit);
    else
        w = measurements{i};
        use = w.status=="accepted";
        t = w.time_sec(use);
        y = w.delay_sec(use);
        if isempty(t), continue, end
        % A comparison that switches polarity cannot corroborate a ramp.
        if different_pair && abs(mean(sign(w.peak_r(use))))<0.8, continue, end
        % Test any conflicting comparison with real support on both sides.
        % A short window grid can be too sparse to fit a second slope.
        if probe.status=="accepted"
            edges = z(1:2);
        else
            edges = probe.candidate.center_sec+[-180 180];
        end
        left = t<edges(1)-widths(i)/2;
        right = t>edges(2)+widths(i)/2;
        if min(nnz(left),nnz(right))<4, continue, end
        residual = y-probe.fit.baseline(2)*t;
        jump = median(residual(right))-median(residual(left));
        conflict = abs(jump-z(3))>0.0075;
        % Equal flank levels do not establish agreement on the shape.
        % Veto an unresolved jump or contradictory trend with real
        % interior support, even if it comes from a different modality.
        inner = t>edges(1)+widths(i)/2 & t<edges(2)-widths(i)/2;
        if nnz(inner)>=5 && max(diff([edges(1);t(inner);edges(2)]))<=0.45*diff(edges)
            unresolved = other.status=="review" && isfinite(other.step(2)) && ...
                abs(other.step(2))>=0.005 && widths(i)<=probe.width_sec;
            conflict = conflict || unresolved || ...
                (probe.status=="accepted" && other.status=="linear" && abs(z(3))>0.005);
            if probe.status=="accepted" && different_pair
                % A different pair can resolve the change even if it cannot
                % estimate both knots itself. Compare its observed rise at
                % the proposed knots, allowing a fixed pair-specific offset.
                x = t(inner);
                r = residual(inner);
                [a,b] = find(triu(true(numel(x)),1));
                rise = diff(edges)*median((r(b)-r(a))./(x(b)-x(a)));
                supports = sign(rise)==sign(z(3)) && abs(rise-z(3))<=0.005 ...
                    && sign(jump)==sign(z(3));
                conflict = conflict || ~supports;
            end
        end
    end
    if conflict
        probe.status = "review";
        probe.reason = "Fine timing evidence disagrees with " + pairs(i) + ...
            " (" + widths(i) + " s)";
        return
    end
    if different_pair && supports
        probe.corroborating_pairs = unique([probe.corroborating_pairs; pairs(i)],'stable');
    end
end
end

function fit = boundary_fit(t,y,width,probe)
% Search for a one-sided bend. Swap the time direction at the opening
% so that both edges use exactly the same fixed-endpoint solver.
interval = probe.interval_sec;
opening = probe.edge=="start";
if opening
    pivot = interval(2);
    t = pivot-flipud(t);
    y = flipud(y);
end
fit = fit_terminal_drift(t,y,width,interval,true);
fit.corroboration_only = false;
if fit.status~="accepted", return, end
% A supported interior ramp always belongs to the ordinary rapid path.
% Never force one of its observed knots onto a recording boundary.
interior = fit_drift_zone(t,y,width);
if interior.status=="accepted"
    fit.status = "review";
    fit.reason = "An interior change has ordinary observations on both sides";
    return
end
if opening
    % Reversing a ramp swaps its two levels. The initial delay must
    % already include the original (backward) increment at time zero.
    fit.baseline = [fit.baseline*[1;pivot]+fit.zone(3) -fit.baseline(2)];
    fit.zone = [0 pivot-fit.zone(1) -fit.zone(3)];
    fit.step_baseline = [fit.step_baseline*[1;pivot]+fit.step(2) -fit.step_baseline(2)];
    fit.step = [pivot-fit.step(1) -fit.step(2)];
    fit.boundary_range_sec = pivot-flipud(fliplr(fit.boundary_range_sec));
    fit.rates.ppm = -fliplr(fit.rates.ppm);
    fit.rates.count = fliplr(fit.rates.count);
end
fit.reason = "Supported rapid rate change at recording "+probe.edge;
end

function conflict = boundary_conflict(w,width,fit)
% Without two flanks, use the observed change inside the ramp. A third
% comparison may have a constant bias but should see the same rise.
conflict = false;
z = fit.zone;
use = w.status=="accepted" & w.time_sec>=z(1)+width/2 & w.time_sec<=z(2)-width/2;
t = w.time_sec(use);
if numel(t)<8 || abs(mean(sign(w.peak_r(use))))<.8, return, end
f = (t-z(1))/diff(z(1:2));
a = f<=.3;
b = f>=.7;
if min(nnz(a),nnz(b))<3, return, end
y = w.delay_sec(use)-fit.baseline(2)*t;
r = y-z(3)*f;
noise = max(median(abs(r(a)-median(r(a)))),median(abs(r(b)-median(r(b)))));
conflict = abs(median(r(b))-median(r(a)))>max(.005,4*noise);
end
