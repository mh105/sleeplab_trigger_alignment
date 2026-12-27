function result = fit_terminal_drift(t,y,width_sec,interval,rapid)
%FIT_TERMINAL_DRIFT Test one sustained rate change through a known endpoint.
% Use accepted windows of one pair in a continuous segment, all in seconds.
% INTERVAL includes ordinary drift before the onset. Its end stays fixed in
% every refit. Only "accepted" authorizes correction. "retry" permits one
% residual search followed by revalidation of this first change.
% RAPID additionally gates short boundary probes before block deletion.
if nargin<5, rapid = false; end
result = struct('status',"review",'reason',"Insufficient terminal evidence", ...
    'zone',nan(1,3),'baseline',nan(1,2),'step',nan(1,2), ...
    'step_baseline',nan(1,2),'cv_mae_sec',nan(1,3), ...
    'boundary_range_sec',nan(2),'spread_sec',NaN,'p95_sec',NaN,'rates',[]);
t = double(t(:));
y = double(y(:));
if numel(t)<18 || numel(t)~=numel(y) || any(~isfinite([t;y])) || ...
        any(diff(t)<=0) || ~isscalar(width_sec) || ~isfinite(width_sec) || ...
        width_sec<=0 || t(end)-t(1)<max(120,4*width_sec) || ...
        numel(interval)~=2 || any(~isfinite(interval)) || ...
        t(1)<interval(1) || t(end)>interval(2)
    return
end
v = interval(2);
[ramp,jump] = models(t,y,width_sec);
u = ramp(4);
result.baseline = ramp(1:2);
result.zone = [u v ramp(3)*(v-u)];
result.step = jump([4 3]);
result.step_baseline = jump(1:2);
if rapid
    % The rapid screen usually compares separated ordinary flanks. At
    % the physical edge only the observed rise is available. Apply the
    % same 8 ms minimum and local noise guard to that rise. Longer ramps
    % remain subject to the corroborated sustained-drift detector.
    residual = y-ramp(1)-ramp(2)*t-ramp(3)*shape(t-u,width_sec,false);
    if v-u>600 || abs(result.zone(3))<max(.008,5*median(abs(diff(residual))))
        result.reason = "No rapid boundary contrast";
        return
    end
end
if max(abs([result.zone(3) jump(3)]))<0.005
    result.status = "linear";
    result.reason = "No material terminal change";
    return
end

% No return to the old rate is observable. Require actual evidence near
% the endpoint and on both sides of the one observed boundary.
inside = t>=u+width_sec/2 & t<=v-width_sec/2;
radius = max(30,2*width_sec);
if nnz(inside)<5 || nnz(t<u-width_sec/2)<5 || u-t(1)<60 || ...
        ~any(t<u & t>=u-radius) || ~any(t>u & t<=u+radius) || ...
        ~any(inside & t>=v-max(120,2*width_sec)) || ...
        max(diff([u;t(inside);v]))>0.45*(v-u)
    result.reason = "Insufficient evidence at the onset or through the end";
    return
end
result.rates = drift_zone_rates(t,y,width_sec,result.zone,ramp(2));
if rapid && result.rates.status~="consistent"
    result.reason = "Within-zone rates show " + result.rates.status;
    return
end

% Refit all free parameters for blocks on both sides of the onset. A
% short preceding span must not be held out in its entirety. Exclude
% both windows' 3 s filter padding from training.
block = max([10,width_sec,(v-u)/12]);
blocks = floor((t-u)/block);
blocks(t<u) = floor((t(t<u)-u)/max([10,width_sec,(u-t(1))/12]));
folds = unique(blocks(t<v));
fits = repmat(ramp,numel(folds)+1,1);
err = nan(numel(t),3);
for k = 1:numel(folds)
    test = blocks==folds(k);
    train = t<min(t(test))-width_sec-6 | t>max(t(test))+width_sec+6;
    if nnz(train & t<u)<4 || nnz(train & inside)<4
        result.reason = "Insufficient support under terminal block deletion";
        return
    end
    [fit,step,line] = models(t(train),y(train),width_sec);
    fits(k+1,:) = fit;
    x = t(test);
    err(test,:) = abs(y(test)-[predict(fit,x,width_sec,false), ...
        predict(step,x,width_sec,true),line(1)+line(2)*x]);
end
result.boundary_range_sec = [min(fits(:,4)) v; max(fits(:,4)) v];
% The largest spread between continuous piecewise lines occurs at a knot
% or endpoint, including the final interval without a following flank.
knots = [interval(1);fits(:,4);v];
values = fits(:,1)' + knots*fits(:,2)' + max(0,knots-fits(:,4)').*fits(:,3)';
result.spread_sec = max(max(values,[],2)-min(values,[],2));
errors = sort(err(inside,1));
result.p95_sec = errors(ceil(0.95*numel(errors)));
% Compare the alternatives on both sides of the onset. A step model can
% match a long terminal line by assigning its rate to the entire segment,
% at the cost of a large error on the preceding ordinary shoulder.
shoulder = t<=u-width_sec/2;
mae = mean(err(inside | shoulder,:),1);
result.cv_mae_sec = mae;
if any(~isfinite([mae result.spread_sec result.p95_sec]))
    result.reason = "Indeterminate held-out timing";
elseif abs(result.zone(3))<0.005 || any(sign(fits(:,3))~=sign(ramp(3)))
    result.reason = "Unstable direction of terminal change";
elseif mae(1)+max(0.0004,0.15*mae(1))>=min(mae(2:3))
    result.reason = "Held-out delays cannot separate terminal drift from a jump or line";
elseif result.rates.status~="consistent"
    result.reason = "Within-zone rates show " + result.rates.status;
elseif result.spread_sec>0.005 || result.p95_sec>0.015
    result.status = "retry";
    result.reason = "Supported terminal drift exceeds timing limits";
else
    result.status = "accepted";
    result.reason = "Supported sustained rate change through the recording end";
end
end

function [ramp,jump,line] = models(t,y,w)
% Profile the continuous hinge and a window-blurred step independently.
% Solve in centered, scaled coordinates on each training subset.
origin = mean(t);
span = t(end)-t(1);
X = [ones(size(t)) (t-origin)/span];
[~,b] = robust_line(X,y);
line = [b(1)-origin*b(2)/span b(2)/span];
grid = linspace(t(4),t(end-3),33);
for step = [false true]
    objective = @(u) robust_line([X shape(t-u,w,step)],y);
    costs = arrayfun(objective,grid);
    [best,k] = min(costs);
    [u,loss] = fminbnd(objective,grid(max(1,k-1)),grid(min(end,k+1)));
    if best<loss, u = grid(k); end
    [~,b] = objective(u);
    p = [b(1)-origin*b(2)/span b(2)/span b(3) u];
    if step, jump = p; else, ramp = p; end
end
end

function [loss,b] = robust_line(X,y)
% Same 1 ms soft-L1 objective as the temporary rate-change fit.
b = X\y;
for i = 1:15
    scale = (1+((X*b-y)/0.001).^2).^(-0.25);
    next = (X.*scale)\(y.*scale);
    change = max(abs(X*(b-next)));
    b = next;
    if change<1e-7, break, end
end
loss = sum(hypot(0.001,X*b-y)-0.001);
end

function g = shape(d,w,step)
% Average the change over a window whose center lies d seconds from onset.
if step
    g = min(1,max(0,d/w+0.5));
else
    g = max(0,d);
    cross = abs(d)<w/2;
    g(cross) = (d(cross)+w/2).^2/(2*w);
end
end

function y = predict(p,t,w,step)
y = p(1)+p(2)*t+p(3)*shape(t-p(4),w,step);
end
