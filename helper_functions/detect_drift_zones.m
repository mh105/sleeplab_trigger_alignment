function candidates = detect_drift_zones(windows,polarities,restarts)
%DETECT_DRIFT_ZONES Locate persistent changes in the physiological delay.
% Use only original, accepted measurements on the elapsed EDF clock. Never
% contrast across a restart or between channels. The centers suggest where
% to remeasure, not how to correct any sample.
% POLARITIES contains the original ECG vote per segment. A zero vote
% excludes ECG from this scan, just as it does from local refinement.
if nargin < 2, polarities = []; end
candidates = table('Size',[0 5],'VariableTypes',{'double','string','double','double','double'}, ...
    'VariableNames',{'segment','pair','center_sec','contrast_sec','lag_sec'});
good = windows.status == "accepted" & isfinite(windows.delay_sec);
% A clinical restart can occur between two correctly paired triggers.
% Keep the true segment ID for HD lookup and the ECG polarity vote.
interval = ones(height(windows),1);
if nargin>=3 && ~isempty(restarts)
    for j=1:height(restarts)
        interval = interval+(windows.time_sec>=restarts.flat_end_sec(j));
        good = good & ~(windows.time_sec>=restarts.flat_start_sec(j) & ...
            windows.time_sec<restarts.flat_end_sec(j));
    end
end
groups = unique([windows.segment(good) interval(good)],'rows');
[names,priority] = physiology_pairs();
for g = 1:size(groups,1)
    s = groups(g,1);
    part = windows(good & windows.segment==s & interval==groups(g,2),:);
    % Scan every pair separately. Break ties at identical centers in the
    % same order used for refinement, keeping all proposals for review.
    pairs = names(priority);
    for pair = pairs(ismember(pairs,part.pair))
        w = sortrows(part(part.pair==pair,:),'time_sec');
        if pair=="ECG" && ~isempty(polarities)
            if polarities(s)==0, continue, end
            if ismember('peak_r',w.Properties.VariableNames)
                w = w(sign(w.peak_r)==polarities(s),:);
            end
        elseif pair=="ECG" && ismember('peak_r',w.Properties.VariableNames) && ...
                ~any(windows.segment==s & windows.pair=="ECG" & windows.status=="polarity mismatch")
            % Standalone replay without saved votes. A mismatch row
            % already proves the vote was decisive before filtering.
            [w,polarity] = filter_ecg_polarity(w);
            if polarity==0, continue, end
            w = w(w.status=="accepted",:);
        end
        if height(w)<10, continue, end
        [center,change,lag] = scan(w.time_sec,w.delay_sec);
        for k = 1:numel(center)
            candidates(end+1,:) = {s,pair,center(k),change(k),lag(k)}; %#ok<AGROW>
        end
    end
end
% Different modalities can suggest the same region. Remeasure all pairs
% there once. Distinct nearby transitions need review during refinement.
candidates = sortrows(candidates,'center_sec');
end

function [center,change,lag] = scan(t,y)
% Limit the baseline separation to an eighth of this segment. On a short
% segment most ten-minute differences could span the very same change.
center = []; change = []; lag = [];
separation = min(600,(t(end)-t(1))/8);
j = interp1(t,1:numel(t),t+separation,'nearest',NaN);
i = find(isfinite(j) & j>(1:numel(t))');
if isempty(i), return, end
j = j(i);
rate = median((y(j)-y(i))./(t(j)-t(i)));
r = y-rate*(t-t(1));
noise = median(abs(diff(r))); % close to one SD for independent Gaussian errors
limit = max(0.008,5*noise);
% Five-minute medians separated by six minutes. Require at least three
% observations per flank, a stable level there and repeated contrasts.
grid = (ceil((t(1)+300)/30)*30:30:t(end)-300)';
delta = zeros(size(grid));
mid = delta;
for k = 1:numel(grid)
    d = t-grid(k);
    left = d>=-480 & d< -180;
    right = d>=180 & d<480;
    if nnz(left)<3 || nnz(right)<3, continue, end
    a = median(r(left)); b = median(r(right));
    spread = max(median(abs(r(left)-a)),median(abs(r(right)-b)));
    if abs(b-a) >= max(limit,3*spread)
        delta(k) = b-a;
        mid(k) = (a+b)/2+rate*(grid(k)-t(1));
    end
end
edges = [0;find(diff(sign(delta))~=0);numel(delta)];
for k = 1:numel(edges)-1
    idx = edges(k)+1:edges(k+1);
    if numel(idx)<3 || ~delta(idx(1)), continue, end
    plateau = idx(abs(delta(idx))>=0.85*max(abs(delta(idx))));
    peak = plateau(ceil(end/2));
    center(end+1) = grid(peak); %#ok<AGROW>
    change(end+1) = delta(peak); %#ok<AGROW>
    lag(end+1) = mid(peak); %#ok<AGROW>
end
end
