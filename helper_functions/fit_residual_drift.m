function result = fit_residual_drift(t,y,width_sec,interval,allow_bias)
%FIT_RESIDUAL_DRIFT Test one extra linear change on a fixed first correction.
% Times, residual delays, width and [first onset, recording end] are in
% seconds. A witness may have a constant channel bias. Only the signed
% increment in zone = [start end change] can enter the correction.
% Refit on deletion of occupied blocks within the secondary change only.
% cv_mae_sec compares errors of the ramp, a step and no extra correction.
% slope_deviation is the maximum fractional change across those refits.
if nargin<5, allow_bias = false; end
result = struct('status',"review",'reason',"Insufficient residual evidence", ...
    'zone',nan(1,3),'terminal',false,'bias_sec',NaN,'spread_sec',NaN, ...
    'p95_sec',NaN,'slope_deviation',NaN,'cv_mae_sec',nan(1,3), ...
    'boundary_range_sec',nan(2),'n_blocks',0);
t = double(t(:));
y = double(y(:));
if numel(t)~=numel(y) || numel(interval)~=2 || any(~isfinite(interval)) || ...
        interval(1)>=interval(2) || ~isscalar(width_sec) || ...
        ~isfinite(width_sec) || width_sec<=0 || any(~isfinite([t;y])) || any(diff(t)<=0)
    return
end
half = width_sec/2;
stop = interval(2);
keep = t>=interval(1)+half & t<=stop-half;
t = t(keep);
y = y(keep);
if numel(t)<18 || t(end)-t(1)<max(120,4*width_sec), return, end
[ramp,~] = models(t,y,width_sec,stop,allow_bias);
result.zone = ramp(1:3);
result.bias_sec = ramp(4);
u = ramp(1); v = ramp(2);
result.terminal = v==stop;
inside = t>=u+half & t<=v-half;
if abs(ramp(3))<0.005 || v-u<30 || nnz(inside)<5 || ...
        max(diff([u;t(inside);v]))>0.45*(v-u) || nnz(t<u-half)<5 || ...
        u-t(1)<60 || (~result.terminal && (nnz(t>v+half)<5 || t(end)-v<60)) || ...
        (result.terminal && stop-t(end)>max(120,2*width_sec))
    result.reason = "Immaterial change, possible jump or missing support";
    return
end

% Flanks anchor the fit but never constitute test blocks. Remove any
% training window sharing samples or the 3 s filter padding on either side.
blocks = floor((t-u)/max([10,width_sec,(v-u)/12]));
folds = unique(blocks(inside));
result.n_blocks = numel(folds);
fits = repmat(ramp,numel(folds)+1,1);
errors = nan(numel(t),3);
for k = 1:numel(folds)
    test = inside & blocks==folds(k);
    train = t<min(t(test))-width_sec-6 | t>max(t(test))+width_sec+6;
    if nnz(train & t<u)<4 || (~result.terminal && nnz(train & t>v)<4) || ...
            nnz(train & inside)<2
        result.reason = "Insufficient support under secondary block deletion";
        return
    end
    [fit,jump] = models(t(train),y(train),width_sec,stop,allow_bias);
    fits(k+1,:) = fit;
    unchanged = double(allow_bias)*median(y(train));
    errors(test,:) = abs(y(test)-[predict(fit,t(test),width_sec) ...
        predict(jump,t(test),width_sec) repmat(unchanged,nnz(test),1)]);
end
result.cv_mae_sec = mean(errors(inside,:),1);
held = sort(errors(inside,1));
result.p95_sec = held(ceil(0.95*numel(held)));
result.boundary_range_sec = [min(fits(:,1:2));max(fits(:,1:2))];
% Compare the extra signed slopes, excluding all first-level drift. The
% widest prediction spread of continuous lines occurs at one of the knots.
slopes = fits(:,3)./(fits(:,2)-fits(:,1));
result.slope_deviation = max(abs(slopes/slopes(1)-1));
knots = [interval(:);fits(:,1);fits(:,2)];
predictions = fits(:,4)' + min(max(0,knots-fits(:,1)'), ...
    (fits(:,2)-fits(:,1))').*slopes';
result.spread_sec = max(max(predictions,[],2)-min(predictions,[],2));
mae = result.cv_mae_sec;
if any(~isfinite([mae result.spread_sec result.slope_deviation result.p95_sec]))
    result.reason = "Indeterminate secondary timing";
elseif mae(1)+max(0.0004,0.15*mae(1))>=min(mae(2:3))
    result.reason = "Secondary drift cannot be separated from a jump or no change";
elseif result.spread_sec>0.010 || result.slope_deviation>0.5
    result.reason = "Unstable secondary timing under block deletion";
elseif result.p95_sec>0.015
    result.reason = "Excessive secondary held-out error";
else
    result.status = "accepted";
    result.reason = "Supported secondary rate change";
end
end

function [ramp,step] = models(t,y,w,stop,allow_bias)
% Search the full residual interval in every fold. Include a return to
% the first rate and a distinct model with the end fixed at the last sample.
grid = linspace(t(1),t(end),29);
best = Inf;
step_loss = Inf;
last = Inf;
for i = 2:numel(grid)-1
    for j = i:numel(grid)
        edges = grid([i j]);
        if j==numel(grid), edges(2)=stop; end
        cost = objective(edges,t,y,w,allow_bias,1);
        if i==j
            if cost<step_loss, step_loss=cost; cut=edges(1); end
        elseif j==numel(grid)
            if cost<last, last=cost; terminal=edges(1); end
        elseif cost<best
            best=cost; initial=edges;
        end
    end
end
loss = @(edges)objective(edges,t,y,w,allow_bias,12);
options = optimset('TolX',0.02,'Display','off');
% Use the same two-boundary mesh as fit_drift_zone. Older EEGLAB versions
% put an incompatible Octave implementation of fminsearch on the path.
spacing = grid(2)-grid(1);
directions = [-1 -1;-1 0;-1 1;0 -1;0 1;1 -1;1 0;1 1];
uv = initial;
mesh = spacing/2;
best = loss(uv);
for iter = 1:48
    neighbors = uv+mesh*directions;
    previous = best;
    for k = 1:size(neighbors,1)
        trial = neighbors(k,:);
        if trial(1)>=trial(2) || trial(2)>stop, continue, end
        value = loss(trial);
        if value<best
            uv = trial;
            best = value;
        end
    end
    if previous<=best
        mesh = mesh/2;
        if mesh<.02, break, end
    end
end
left = fminbnd(@(z)loss([z stop]),max(t(1),terminal-spacing), ...
    min(t(end),terminal+spacing),options);
[end_cost,to_end] = objective([left stop],t,y,w,allow_bias,12);
[cost,ramp] = objective(uv,t,y,w,allow_bias,12);
% Do not infer a brief return to the first slope from the final few
% observations when the two models differ by less than a material change.
if uv(2)>t(end) || end_cost<=cost || ...
        (nnz(t>uv(2)+w/2)<5 && abs(to_end(3)-ramp(3))<0.005)
    ramp = to_end;
end
at = fminbnd(@(z)loss([z z]),max(t(1),cut-spacing),min(t(end),cut+spacing),options);
if loss([at at])<loss([cut cut]), cut=at; end
[~,step] = objective([cut cut],t,y,w,allow_bias,12);
end

function [cost,p] = objective(edges,t,y,w,allow_bias,iterations)
cost = Inf;
if edges(1)<t(1) || edges(2)<edges(1), return, end
X = predict([edges 1 0],t,w);
if all(X==X(1)), return, end
if allow_bias, X(:,2)=1; end
% Soft L1 with a 1 ms scale, as for the first-level zone.
b = X\y;
for k = 2:iterations
    weight = (1+((X*b-y)/0.001).^2).^(-0.25);
    next = (X.*weight)\(y.*weight);
    change = max(abs(next-b));
    b = next;
    if change<1e-7, break, end
end
cost = sum(hypot(0.001,X*b-y));
p = [edges b(1) 0];
if allow_bias, p(4)=b(2); end
end

function y = predict(p,t,w)
% Average a ramp or instantaneous step over the observation width.
u = p(1); v = p(2);
g = min(1,max(0,(t+w/2-v)/w));
if v>u
    a = max(t-w/2,u);
    b = min(t+w/2,v);
    g = g+max(0,b-a)/w.*((a+b)/2-u)/(v-u);
end
y = p(4)+p(3)*g;
end
