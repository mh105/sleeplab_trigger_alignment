function [zones,report] = detect_sustained_drift(windows,clock,occupied,extended)
%DETECT_SUSTAINED_DRIFT Find shared, gradual changes on the EDF time axis.
% Search the original grid independently of the short-contrast detector.
% Neither the fitted clock nor the ECG position model enters this search.
% Each accepted zone is [start end extra delay] in seconds. Exclude existing
% zones and never borrow flanks from another trigger segment or clinical era.
if nargin<3 || isempty(occupied), occupied = zeros(0,3); end
% A failed recording fit can expose a change longer than the ordinary
% search. Extend the context as well as the duration so a long ramp still
% needs observations of the ordinary rate. All evidence tests stay fixed.
if nargin<4, extended = false; end
grid = struct('width',90,'radius',120,'edge_span',150);
% A four-hour boundary change still needs at least half its duration
% of ordinary measurements. The interior scan has flanks on both sides.
wide = struct('width',240,'radius',180,'edge_span',360);
if extended, grid = wide; end
radius = grid.radius;
cuts = occupied(:,1:2);
if isfield(clock,'restarts') && ~isempty(clock.restarts)
    r = clock.restarts;
    cuts = [cuts;min(r.flat_start_sec,r.gap_start_sec) max(r.flat_end_sec,r.gap_end_sec)];
end
good = windows.status=="accepted" & isfinite(windows.delay_sec) & ...
    windows.time_sec>=clock.usable_sec(1) & windows.time_sec<=clock.usable_sec(2);
% A locally consistent ECG stretch cannot overrule the segment-wide vote.
% Apply it once before splitting at occupied zones, restarts or scan edges.
ecg = windows.pair=="ECG";
for s = unique(windows.segment(ecg))'
    rows = ecg & windows.segment==s;
    if ~ismember('peak_r',windows.Properties.VariableNames)
        good(rows) = false;
        continue
    end
    if isfield(clock,'ecg_polarity') && ~isempty(clock.ecg_polarity)
        polarity = clock.ecg_polarity(s);
    else
        % Standalone replay may have the original measurements or the
        % filtered table. Reconstruct the vote on a copy of the full segment.
        vote = windows(rows,:);
        vote.status(vote.status=="polarity mismatch") = "accepted";
        [~,polarity] = filter_ecg_polarity(vote);
    end
    good(rows) = good(rows) & polarity~=0 & sign(windows.peak_r(rows))==polarity;
end
for k = 1:size(cuts,1)
    good = good & (windows.time_sec<cuts(k,1) | windows.time_sec>cuts(k,2));
end
w = windows(good,:);
part = sum(w.time_sec>=cuts(:,2)',2);
zones = zeros(0,3);
report = table();
groups = unique([w.segment part],'rows');
for g = groups'
    x = sortrows(w(w.segment==g(1) & part==g(2),:),'time_sec');
    if numel(unique(x.pair))<2, continue, end
    % Bound the cost and keep the comparison local even on a very long night.
    % Fit in minutes and milliseconds, then convert back to EDF seconds.
    t = x.time_sec/60;
    stop = clock.duration_sec;
    opening = g(1)==1 && g(2)==0 && clock.usable_sec(1)==0;
    terminal = g(1)==numel(clock.start_sec) && g(2)==size(cuts,1) && clock.usable_sec(2)==stop;
    candidates = table();
    start_grid = grid;
    end_grid = grid;
    for center = ceil((t(1)+15)/30)*30:30:t(end)-15
        near = abs(t-center)<=radius;
        c = candidate(x,near,center,max(t(1),center-radius),min(t(end),center+radius),false,grid.width);
        if isempty(c), continue, end
        % Long interior fits can clip off the actual recording edge and
        % mistake the ordinary flank for an opposite change. Compare the
        % two models on the same uninterrupted observations at that edge.
        if extended
            first = (t<=grid.edge_span | near) & c.start_sec<60*grid.width;
            last = (t>=stop/60-grid.edge_span | near) & stop-c.end_sec<60*grid.width;
        else
            first = near & center<=radius;
            last = near & stop/60-center<=radius;
        end
        if (opening && any(first) && prefer_edge(x(first,:),c,0,1,grid.width)) || ...
                (terminal && any(last) && prefer_edge(x(last,:),c,stop,-1,grid.width))
            continue
        end
        % A width pinned to the ordinary search ceiling can represent
        % just the middle of a longer change reaching the true endpoint.
        % Reserve the longer search only if it wins on both witnesses.
        if ~extended && c.end_sec-c.start_sec==60*grid.width
            if opening && c.start_sec<60*grid.width && prefer_edge(x(t<=wide.edge_span,:),c,0,1,wide.width)
                start_grid = wide;
                continue
            elseif terminal && stop-c.end_sec<60*grid.width && ...
                    prefer_edge(x(t>=stop/60-wide.edge_span,:),c,stop,-1,wide.width)
                end_grid = wide;
                continue
            end
        end
        candidates = [candidates;c]; %#ok<AGROW>
    end
    % Several scan centers can see the same change. Prefer the most
    % symmetric neighborhood, never adding the same delay twice.
    order = [];
    if ~isempty(candidates), [~,order] = sort(candidates.center_distance); end
    for i = order'
        c = candidates(i,:);
        if any(zones(:,1)<c.end_sec & zones(:,2)>c.start_sec), continue, end
        zones(end+1,:) = [c.start_sec c.end_sec c.change_ms/1000]; %#ok<AGROW>
        report = [report;removevars(c,'center_distance')]; %#ok<AGROW>
    end
    % Only the first matched trigger is a known left boundary. Never move
    % this anchor to a later segment, usable range or clinical restart.
    % Give an observed interior onset priority. Its rise cannot serve as
    % the ordinary post-ramp rate for an earlier change.
    % Limit the one-sided fit to its local context. Check its ordinary
    % slope against the whole uninterrupted interval in background().
    if opening
        right = min([start_grid.edge_span;t(end);zones(:,1)/60]);
        c = candidate(x,t<=right,0,0,right,true,start_grid.width);
        if ~isempty(c)
            zones(end+1,:) = [0 c.end_sec c.change_ms/1000]; %#ok<AGROW>
            report = [report;removevars(c,'center_distance')]; %#ok<AGROW>
        end
    end
    % Apply the same one-sided test from the final matched trigger.
    % Reversing both time and delay preserves the signed extra rate and
    % increment. An occupied terminal fit or a shortened end rules it out.
    if terminal
        left = max([stop-end_grid.edge_span*60;x.time_sec(1);zones(:,2)]);
        last = flipud(x);
        last.time_sec = stop-last.time_sec;
        last.delay_sec = -last.delay_sec;
        c = candidate(last,last.time_sec<=stop-left,0,0,(stop-left)/60,true,end_grid.width);
        if ~isempty(c)
            c.left_sec = left;
            c.start_sec = stop-c.end_sec;
            c.end_sec = stop;
            c.right_sec = stop;
            zones(end+1,:) = [c.start_sec stop c.change_ms/1000]; %#ok<AGROW>
            report = [report;removevars(c,'center_distance')]; %#ok<AGROW>
        end
    end
end
if ~isempty(zones)
    [zones,order] = sortrows(zones,1);
    report = report(order,:);
end
end

function yes = prefer_edge(x,c,anchor,direction,max_minutes)
% Require the full one-sided test, including held-out blocks and a second
% witness. Both original signals must favor it on identical observations.
yes = false;
if direction<0, x = flipud(x); end
x.time_sec = direction*(x.time_sec-anchor);
x.delay_sec = direction*x.delay_sec;
edge = candidate(x,true(height(x),1),0,0,x.time_sec(end)/60,true,max_minutes);
pairs = [c.pair c.witness];
if isempty(edge) || ~all(ismember(pairs,[edge.pair edge.witness])), return, end
knots = sort(direction*([c.start_sec c.end_sec]-anchor));
for pair = pairs
    use = x.pair==pair;
    if ismember('peak_r',x.Properties.VariableNames)
        s = sign(x.peak_r(use));
        use(use) = s==sign(sum(s));
    end
    t = x.time_sec(use);
    y = x.delay_sec(use);
    base = [ones(size(t)) t];
    hinge = [base min(1,t/edge.end_sec)];
    interior = [base max(0,min(1,(t-knots(1))/diff(knots)))];
    if norm(y-hinge*(hinge\y),1)>=norm(y-interior*(interior\y),1), return, end
end
yes = true;
end

function c = candidate(x,near,center,left,right,initial,max_minutes)
[names,priority] = physiology_pairs();
if initial
    % With no preceding flank, give two scalp measurements precedence
    % over an ECG peak which may move with a change of position.
    priority = [priority(names(priority)~="ECG") priority(names(priority)=="ECG")];
end
t = x.time_sec/60-center;
fits = {};
for pair = names(priority)
    idx = near & x.pair==pair;
    if nnz(idx)<18, continue, end
    if ismember('peak_r',x.Properties.VariableNames)
        s = sign(x.peak_r(idx));
        if abs(mean(s))<0.8, continue, end
        idx(idx) = s==sign(sum(s));
    end
    f = search(t(idx),1000*x.delay_sec(idx),initial,max_minutes);
    if ~isempty(f) && background(t(x.pair==pair),1000*x.delay_sec(x.pair==pair),f)
        f.pair = pair;
        fits{end+1} = f; %#ok<AGROW>
    end
end
c = table();
if numel(fits)<2, return, end
c = combine(fits,x.segment(1),center,left,right,initial);
if ~isempty(c) && contradicted(x(near,:),c,initial), c = table(); end
end

function f = search(t,y,initial,max_minutes)
f = [];
if numel(t)<18 || any(diff(t)<=0), return, end
if initial
    if t(1)>2, return, end
elseif t(1)>-15 || t(end)<15
    return
end
% Only pre-screen the two-knot search. At the start the ramp can occupy
% most of the observations, which biases a preliminary median slope.
if ~initial
    u = y-median(diff(y)./diff(t))*t;
    if range(u)<4, return, end
end
width = min(1,median(diff(t)));
if initial
    % The change may already be in progress. Estimate only its observed
    % portion. Require at least 20 minutes and half a ramp of later data.
    b = (10:max_minutes)';
    a = zeros(size(b));
    keep = b<=t(end-4)-5 & b+max(20,b/2)<=t(end);
    steps = 1:width/2:t(end)-1;
else
    % A grid over both knots avoids initializing every ramp at a step.
    [mid,len] = ndgrid(-30:2:30,10:2:max_minutes);
    a = mid(:)-len(:)/2;
    b = mid(:)+len(:)/2;
    keep = a>=t(5)+5 & b<=t(end-4)-5;
    step_extent = max(60,max_minutes/2+15);
    steps = -step_extent:width/2:step_extent;
end
a = a(keep); b = b(keep);
if isempty(a), return, end
D = [max(0,min(1,(t-a')./(b-a)')) max(0,min(1,(t-steps)/width+.5))];
[beta,j,~,step] = profile(t,y,D,numel(a));
lo = a(j); hi = b(j);
% Leave room to refit either boundary. Changes near the edge of a scan
% are tested in the neighboring scan instead. The amplitude threshold is
% for the whole ramp, independent of the short detector's 8 ms contrast.
if (~initial && abs((lo+hi)/2)>22) || abs(beta(3))<4 || ~covered(t,lo,hi,initial), return, end
pred = beta(1)+t*beta(2)+D(:,j)*beta(3);
noise = median(abs(y-pred));
if abs(beta(3))<4*noise || sum(abs(y-pred))>=sum(abs(y-step)), return, end

% Hold out contiguous blocks and their filter padding. Re-estimate the
% free knots and all nuisance coefficients on the same training rows.
block = min(10,max(2,round((hi-lo)/5)));
fold = floor(t/block);
test = t>=lo-block & t<hi+block;
err = nan(numel(t),3);
curves = pred;
for k = unique(fold(test))'
    idx = fold==k;
    train = t<min(t(idx))-width-.1 | t>max(t(idx))+width+.1;
    if nnz(train & t>=hi)<4, return, end
    if initial
        if nnz(train & t<hi)<5, return, end
    elseif nnz(train & t<lo)<4
        return
    end
    [c,h,l,s] = profile(t,y,D,numel(a),train);
    if sign(c(3))~=sign(beta(3)), return, end
    if initial && abs(b(h)-hi)>max(5,hi/4), return, end
    curves(:,end+1) = c(1)+t*c(2)+D(:,h)*c(3); %#ok<AGROW>
    err(idx,:) = abs(y(idx)-[curves(idx,end) l(idx) s(idx)]);
end
spread = max(range(curves,2));
mae = mean(err(test,:),1);
if spread>5 || mae(1)>=min(mae(2:3)), return, end
f = struct('t',t,'y',y,'a',lo,'b',hi,'amp',beta(3),'slope',beta(2),'spread',spread,'mae',mae);
end

function ok = background(t,y,f)
% A quiet interval between two unrelated rises can look like a local
% deceleration. Require an ordinary rate compatible with the longer record.
% Compare ten-minute medians within each flank, never across the ramp.
idx = t<f.a | t>=f.b;
g = findgroups(floor(t(idx)/10),t(idx)<f.a);
x = accumarray(g,t(idx),[],@median);
d = accumarray(g,y(idx),[],@median);
[i,j] = find(triu((x<f.a)==(x'<f.a),1));
ordinary = median((d(i)-d(j))./(x(i)-x(j)));
ok = numel(i)>=3 && abs(ordinary-f.slope)*(f.b-f.a)<=abs(f.amp)/2;
end

function [beta,j,line,step] = profile(t,y,D,n,train)
% Project out the ordinary offset and rate once for the entire grid.
if nargin<5, train = true(size(t)); end
X = [ones(size(t)) t];
B = X(train,:);
z = y(train);
H = D(train,:);
P = B\[z H];
r = z-B*P(:,1);
R = H-B*P(:,2:end);
den = sum(R.^2,1);
dotprod = r'*R;
gain = dotprod.^2./den;
gain(den<1e-6) = -Inf;
[~,j] = max(gain(1:n));
[~,s] = max(gain(n+1:end)); s = s+n;
amp = dotprod(j)/den(j);
beta = [P(:,1)-P(:,1+j)*amp; amp];
line = X*P(:,1);
step = line + (D(:,s)-X*P(:,1+s))*dotprod(s)/den(s);
end

function yes = covered(t,a,b,initial)
inside = t(t>=a & t<b);
yes = nnz(t>=b)>=5 && numel(inside)>=8 && ...
    max(diff([a;inside;b]))<=(b-a)*.35 && min(t(t>=b))-b<=10;
if initial
    yes = yes && min(inside)-a<=2 && nnz(inside<a+(b-a)/3)>=2 && ...
        nnz(inside>=b-(b-a)/3)>=2 && b-max(inside)<=10;
else
    yes = yes && nnz(t<a)>=5 && a-max(t(t<a))<=10;
end
end

function out = combine(fits,segment,center,left,right,initial)
out = table();
for j = 1:numel(fits)-1
    for k = j+1:numel(fits)
        x = fits{j}; y = fits{k};
        % At least one scalp comparison is mandatory. A constant lead bias
        % is immaterial because each comparison has its own intercept.
        if x.pair=="ECG", [x,y] = deal(y,x); end
        if x.pair=="ECG" || sign(x.amp)~=sign(y.amp) || abs(x.amp-y.amp)>3 || ...
                min(x.b,y.b)-max(x.a,y.a)<0.5*max(x.b-x.a,y.b-y.a)
            continue
        end
        lo = (x.a+y.a)/2; hi = (x.b+y.b)/2;
        if ~covered(x.t,lo,hi,initial) || ~covered(y.t,lo,hi,initial), continue, end
        [u,rx] = rates(x,lo,hi);
        [v,ry] = rates(y,lo,hi);
        amp = (u+v)/2;
        % The two measurements can have different gaps. Require every
        % half-zone rate to be observed, with at least three in each pair.
        common = mean([rx;ry],1,'omitnan');
        expected = 1000*amp/(60*(hi-lo));
        if nnz(isfinite(rx))<3 || nnz(isfinite(ry))<3 || ...
                ~all(isfinite(common)) || any([rx ry]*sign(amp)<=0) || ...
                any(common/expected<0.5 | common/expected>2) || abs(amp)<4 || ...
                abs(u-v)>3 || any([u v]*sign(amp)<=0)
            continue
        end
        % Average the two held-out errors equally, independent of each
        % signal's number of windows. Each must have improved on its own.
        mae = (x.mae+y.mae)/2;
        if mae(1)+max(.15,.08*mae(1))>=min(mae(2:3)), continue, end
        out = struct2table(struct('segment',segment,'start_sec',60*(center+lo), ...
            'end_sec',60*(center+hi),'change_ms',amp,'pair',x.pair,'witness',y.pair, ...
            'left_sec',60*left,'right_sec',60*right,'extra_ppm',expected, ...
            'line_ms',mae(2),'step_ms',mae(3),'ramp_ms',mae(1), ...
            'spread_ms',max(x.spread,y.spread),'center_distance',abs(lo+hi)/2));
        return
    end
end
end

function [amp,r] = rates(f,a,b)
t = f.t;
B = [ones(size(t)) t max(0,min(1,(t-a)/(b-a)))];
c = B\f.y;
amp = c(3);
z = drift_zone_rates(t*60,f.y/1000,60*min(1,median(diff(t))), ...
    [a*60 b*60 amp/1000],c(2)/60000);
r = z.ppm;
end

function veto = contradicted(w,c,initial)
% A third, well-sampled scalp comparison can rule out a spurious change
% seen in two leads. ECG alone cannot veto scalp timing across a turn.
veto = false;
for pair = setdiff(unique(w.pair),[c.pair c.witness "ECG"])'
    part = w(w.pair==pair,:);
    if ismember('peak_r',part.Properties.VariableNames) && abs(mean(sign(part.peak_r)))<0.8
        continue
    end
    t = (part.time_sec-c.start_sec)/60;
    span = (c.end_sec-c.start_sec)/60;
    if ~covered(t,0,span,initial), continue, end
    B = [ones(size(t)) t max(0,min(1,t/span))];
    y = 1000*part.delay_sec;
    b = B\y;
    if abs(b(3)-c.change_ms)>max(3,4*median(abs(y-B*b)))
        veto = true;
        return
    end
end
end
