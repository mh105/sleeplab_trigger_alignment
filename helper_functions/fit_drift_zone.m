function result = fit_drift_zone(t,y,width_sec)
%FIT_DRIFT_ZONE Compare a temporary rate change with a jump or ordinary drift.
% t and y are accepted measurements of one pair in one continuous segment.
% Times, delays and observation width are in seconds. Use a neighborhood
% with evidence on both flanks. Only status "accepted" authorizes a ramp.
% zone = [start end extra_delay], baseline = [intercept slope] at t = 0.
% step = [time extra_delay] and step_baseline describe the alternative.
% cv_mae_sec compares [ramp jump line] inside the proposed transition.
% boundary_range_sec contains the earliest and latest [start end] across
% refits. spread_sec measures uncertainty in the correction itself.
% rates measures observed extra drift in overlapping half-zone windows.
result = struct('status',"review",'reason',"Insufficient local data", ...
    'zone',nan(1,3),'baseline',nan(1,2),'step',nan(1,2), ...
    'step_baseline',nan(1,2),'cv_mae_sec',nan(1,3), ...
    'boundary_range_sec',nan(2),'spread_sec',NaN,'rates',[], ...
    'corroboration_only',false);
t = double(t(:));
y = double(y(:));
if numel(t) < 18 || numel(y) ~= numel(t) || any(~isfinite([t;y])) || ...
        any(diff(t) <= 0) || ~isscalar(width_sec) || ~isfinite(width_sec) || ...
        width_sec <= 0 || t(end)-t(1)<max(120,4*width_sec)
    return
end
[ramp,jump] = models(t,y,width_sec);
result.baseline = ramp(1:2);
result.zone = ramp([4 5 3]);
result.step_baseline = jump(1:2);
result.step = jump([4 3]);
result.rates = drift_zone_rates(t,y,width_sec,result.zone,ramp(2));
if max(abs([jump(3),ramp(3)])) < 0.005
    result.status = "linear";
    result.reason = "No material local change";
    return
end
u = ramp(4); v = ramp(5);
% Windows straddling an instantaneous step can themselves show intermediate
% delays. Require fully interior measurements spanning the transition.
inside = t >= u+width_sec/2 & t <= v-width_sec/2;
if nnz(inside)<5 || max(diff([u;t(inside);v])) > 0.45*(v-u) || ...
        nnz(t < u-width_sec/2)<5 || nnz(t > v+width_sec/2)<5 || ...
        u-t(1)<60 || t(end)-v<60
    result.reason = "Possible jump or missing evidence inside or beside the change";
    return
end

% Refit all parameters, including both boundaries, after deleting contiguous
% blocks. Exclude any training measurement overlapping test data or its
% 3 s filter padding on either side. Include the two shoulders in refits.
block = max([10,width_sec,(v-u)/12]);
blocks = floor((t-u)/block);
folds = unique(blocks(t >= u-block & t <= v+block));
fits = repmat(ramp,numel(folds)+1,1);
err = nan(numel(t),3);
for k = 1:numel(folds)
    test = blocks==folds(k);
    train = t<min(t(test))-width_sec-6 | t>max(t(test))+width_sec+6;
    if nnz(train & t<u)<4 || nnz(train & t>v)<4 || nnz(train & inside)<2
        result.reason = "Insufficient support under local block deletion";
        return
    end
    [fit,step,line] = models(t(train),y(train),width_sec);
    if fit(4)>=fit(5)
        result.reason = "Boundary refit collapsed to a jump";
        return
    end
    fits(k+1,:) = fit;
    err(test,:) = abs(y(test)-[predict(fit,t(test),width_sec), ...
        predict(step,t(test),width_sec),predict(line,t(test),width_sec)]);
end
result.cv_mae_sec = mean(err(inside,:),1);
result.boundary_range_sec = [min(fits(:,4:5));max(fits(:,4:5))];
% The largest difference between two piecewise lines occurs at a knot or
% endpoint. Check instantaneous delays here, without observation averaging.
knots = [t(1);fits(:,4);fits(:,5);t(end)];
values = zeros(numel(knots),size(fits,1));
for k = 1:size(fits,1)
    values(:,k) = predict(fits(k,:),knots,0);
end
result.spread_sec = max(max(values,[],2)-min(values,[],2));
mae = result.cv_mae_sec;
% Provisional local tolerances. Require a practical improvement over both
% alternatives, a stable correction and consistency with the 15 ms global
% prediction limit, even if the zone spans only a few percent of the night.
errors = sort(err(inside,1));
if any(~isfinite(mae)) || ~isfinite(result.spread_sec)
    result.reason = "Indeterminate held-out timing";
elseif mae(1)+max(0.0004,0.15*mae(1)) >= min(mae(2:3))
    result.reason = "Held-out delays cannot separate a ramp from a jump or line";
elseif result.spread_sec>0.005 || any(sign(fits(:,3))~=sign(ramp(3)))
    result.reason = "Unstable timing under local block deletion";
elseif errors(ceil(0.95*numel(errors)))>0.015
    result.reason = "Excessive local held-out error";
elseif result.rates.status~="consistent"
    result.reason = "Within-zone rates show " + result.rates.status;
    % A well-predicted ramp with sparse half-windows may confirm another
    % pair's knots. It cannot establish a correction by itself.
    result.corroboration_only = result.rates.status=="insufficient coverage";
else
    result.status = "accepted";
    result.reason = "Supported temporary rate change";
end
end

function [ramp,jump,line] = models(t,y,w)
% Profile out the intercept, ordinary drift and signed amplitude. Normalize
% time for conditioning when the candidate occurs hours into a recording.
origin = mean(t);
span = t(end)-t(1);
x = (t-origin)/span;
X = [ones(size(x)) x];
[~,b] = robust_line(X,y);
line = parameters(b,origin,span);
% The reduction in squared error from adding a step is the squared
% cumulative residual divided by the step's energy orthogonal to X.
% Bound isolated peaks before locating the split. Refine it continuously
% allowing the step to fall anywhere inside an observation.
r = y-X*b;
limit = max(0.005,6*median(abs(r)));
r = max(-limit,min(limit,r));
r = r-X*(X\r);
n = numel(t);
j = (4:n-4)';
s = cumsum(x);
c = cumsum(r);
energy = j.*(1-j/n)-s(j).^2/sum(x.^2);
[~,best] = max(c(j).^2./energy);
i = j(best);
mid = (t(i)+t(i+1))/2;
cut = fminbnd(@(z) objective([z z],X,t,y,w),max(t(3),t(i)-w),min(t(end-2),t(i+1)+w));
if objective([mid mid],X,t,y,w) <= objective([cut cut],X,t,y,w)
    cut = mid;
end
[~,b] = objective([cut cut],X,t,y,w);
jump = [parameters(b(1:2),origin,span) b(3) cut cut];

% Search independently over both knots, starting both short and broad.
% Move to the best of the eight neighbors or halve the mesh on a stall.
% The search stays local and requires no optimizer on the EEG path.
directions = [-1 -1;-1 0;-1 1;0 -1;0 1;1 -1;1 0;1 1];
best = Inf;
for duration = [max(20,3*w) min(300,span/3)]
    uv = max(t(3),min(t(end-2),mid+[-0.5 0.5]*duration));
    [loss,b] = objective(uv,X,t,y,w);
    mesh = duration/4;
    for iter = 1:40
        neighbors = uv+mesh*directions;
        previous = loss;
        for k = 1:size(neighbors,1)
            [cost,beta] = objective(neighbors(k,:),X,t,y,w);
            if cost < loss
                loss = cost;
                b = beta;
                uv = neighbors(k,:);
            end
        end
        if loss>=previous
            mesh = mesh/2;
            if mesh<0.05, break, end
        end
    end
    if loss < best
        best = loss;
        ramp = [parameters(b(1:2),origin,span) b(3) uv];
    end
end
if ~isfinite(best)
    ramp = jump;
end
end

function p = parameters(b,origin,span)
p = [b(1)-b(2)*origin/span b(2)/span];
end

function [loss,b] = objective(uv,X,t,y,w)
if uv(1)<t(3) || uv(2)>t(end-2) || uv(1)>uv(2)
    loss = Inf;
    b = nan(3,1);
    return
end
[loss,b] = robust_line([X fraction(t,uv,w)],y);
end

function [loss,b] = robust_line(X,y)
% Soft L1 regression with a 1 ms scale, using only base MATLAB.
b = X\y;
for k = 1:10
    scale = (1+((X*b-y)/0.001).^2).^(-0.25);
    next = (X.*scale)\(y.*scale);
    change = max(abs(b-next));
    b = next;
    if change<1e-7, break, end
end
loss = sum(hypot(0.001,X*b-y)-0.001);
end

function y = predict(p,t,w)
y = p(1)+p(2)*t;
if numel(p)>2
    y = y+p(3)*fraction(t,p(4:5),w);
end
end

function g = fraction(t,uv,w)
% Average a unit ramp or jump over the measurement's rectangular support.
u = uv(1); v = uv(2);
if w==0
    g = min(1,max(0,(t-u)/(v-u)));
    return
end
g = min(1,max(0,(t+w/2-v)/w));
if v>u
    left = max(t-w/2,u);
    right = min(t+w/2,v);
    g = g+max(0,right-left)/w.*((left+right)/2-u)/(v-u);
end
end
