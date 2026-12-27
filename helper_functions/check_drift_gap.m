function [gap,status] = check_drift_gap(probe,regular,fit,delivery,previous)
%CHECK_DRIFT_GAP Check coverage inside one otherwise acceptable 180-240 s gap.
% REGULAR contains a single proposing pair in one segment. Short observations
% can establish coverage only. They never enter the fit or regular counts.
gap = [];
left = find(diff(regular.local_sec)>180);
anchors = regular.local_sec(left:left+1).';
status = compose("Gap of %.1f s lacks confirmed short windows",diff(anchors));
if delivery && (isempty(previous) || ~isequal(previous.anchors_sec,anchors))
    return  % New gap, or the original endpoints were lost after resampling.
end
if ~isfield(probe,'regular_width_sec') || ~isfield(probe,'windows10') || ...
        ~isfield(probe,'windows20') || (delivery && ...
        (~isfield(probe,'after10') || ~isfield(probe,'after20')))
    return
end
pair = regular.pair(left);
polarity = sign(regular.peak_r(left));
if ~ismember(polarity,[-1 1]) || sign(regular.peak_r(left+1))~=polarity || ...
        (pair=="ECG" && probe.polarity~=polarity)
    return
end
origin = regular.time_sec(left)-regular.local_sec(left);
parts = cell(2,1);
for width = [10 20]
    b = probe.("windows"+width);
    % Both windows have three seconds of filter padding on each side.
    guard = (probe.regular_width_sec+width)/2+6;
    use = b.pair==pair & b.status=="accepted" & sign(b.peak_r)==polarity & ...
        b.time_sec>=anchors(1)+guard & b.time_sec<=anchors(2)-guard;
    time_sec = b.time_sec(use);
    width_sec = repmat(width,size(time_sec));
    before_sec = b.delay_sec(use)-physiology_delay(fit,origin+time_sec);
    bias_sec = zeros(size(time_sec));
    if pair=="ECG" && isfield(fit,'ecg_position') && fit.ecg_position.active && ...
            isfield(fit.ecg_position,'refit') && fit.ecg_position.refit && ...
            ismember('position_bias_sec',b.Properties.VariableNames)
        bias_sec = b.position_bias_sec(use);
    end
    after_sec = nan(size(time_sec));
    usable = true(size(time_sec));
    if delivery
        a = probe.("after"+width);
        assert(isequal(a.time_sec,b.time_sec) && isequal(a.pair,b.pair), ...
            'verify_retained_drift:WindowMismatch','Short window grids differ.')
        usable = a.status(use)=="accepted" & sign(a.peak_r(use))==polarity;
        after_sec = a.delay_sec(use);
    end
    parts{width/10} = table(time_sec,width_sec,before_sec,after_sec,usable,bias_sec);
end
w = sortrows(vertcat(parts{:}),'time_sec');
w.selected = false(height(w),1);
gap = struct('anchors_sec',anchors,'windows',w,'max_spacing_sec',NaN);
% A contradicting observation cannot be avoided by choosing another width.
r = w.before_sec-w.bias_sec;
if delivery, r = [r;w.after_sec(w.usable)-w.bias_sec(w.usable)]; end
if any(~isfinite(r) | abs(r)>0.015)
    status = "Short-window residual exceeds 15 ms or is missing";
    return
end
if nnz(w.usable)<3, return, end

% Test every independent triple on the two small grids. For a gap <=240 s
% a pair straddling the midpoint plus a third center suffices whenever a
% longer admissible sequence exists. Keep the smallest worst spacing.
idx = nchoosek(find(w.usable).',3);
t = reshape(w.time_sec(idx),size(idx));
h = reshape(w.width_sec(idx),size(idx))/2+3;
middle = mean(anchors);
ok = t(:,1)<middle & t(:,3)>middle & all(diff(t,1,2)>=h(:,1:2)+h(:,2:3),2);
if ~any(ok), return, end
spacing = max([t(:,1)-anchors(1) diff(t,1,2) anchors(2)-t(:,3)],[],2);
spacing(~ok) = Inf;
[gap.max_spacing_sec,best] = min(spacing);
gap.windows.selected(idx(best,:)) = true;
if gap.max_spacing_sec<=120
    status = "within tolerance";
else
    status = "Short-window spacing exceeds 120 s";
end
end
