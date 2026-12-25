function [candidate,checks] = select_wide_offset(peaks)
%SELECT_WIDE_OFFSET Nominate a center for a new ordinary lag search.
% WINDOW identifies one of 20 fixed times. Missing rows and NaN peaks do
% not vote. The odd windows select the center and polarity of each pair
% of methods. Even windows can confirm or veto, never move that center.
% These measurements must not enter the recording-wide fit.
[names,priority] = physiology_pairs();
names = names(priority);
[delay,r] = peak_grid(peaks,names);
eligible = abs(r)>=.10 & abs(delay)>physiology_search_seconds() & ...
    abs(delay)<wide_search_seconds()-.050;
odd = mod((1:20)',2)==1;
radius = .100 + 1e-12;
methods = nchoosek(1:numel(names),2);
n = size(methods,1);
checks = table(reshape(names(methods(:,1)),[],1),reshape(names(methods(:,2)),[],1), ...
    nan(n,1),zeros(n,1),zeros(n,1),repmat("insufficient discovery",n,1), ...
    'VariableNames',{'pair_a','pair_b','delay_sec','discovery_count','validation_count','status'});
candidate = [];
centers = [];
polarities = zeros(0,numel(names));
for k = 1:n
    columns = methods(k,:);
    agree = all(eligible(:,columns),2) & abs(diff(delay(:,columns),1,2))<=.030+1e-12;
    lag = mean(delay(:,columns),2);
    signs = sign(r(:,columns));
    train = agree & odd;
    test = agree & ~odd;
    discovery = clusters(lag(train),signs(train,:),radius);
    % Also look for a repeated rival in the held-out data, solely as a
    % veto. A different method or polarity cannot rescue a failed repeat.
    rivals = [discovery; clusters(lag(test),signs(test,:),radius)];
    if isempty(rivals), continue, end
    centers = [centers; rivals(:,1)]; %#ok<AGROW>
    votes = zeros(size(rivals,1),numel(names));
    votes(:,columns) = rivals(:,2:3);
    polarities = [polarities; votes]; %#ok<AGROW>
    if isempty(discovery), continue, end

    [count,best] = max(discovery(:,4));
    center = discovery(best,1);
    repeat = test & all(signs==discovery(best,2:3),2) & abs(lag-center)<=radius;
    checks.delay_sec(k) = center;
    checks.discovery_count(k) = count;
    checks.validation_count(k) = nnz(repeat);
    checks.status(k) = "unconfirmed";
    if nnz(repeat)>=4, checks.status(k) = "confirmed"; end
end
if isempty(centers), return, end
if range(centers)>radius || any(any(polarities>0,1) & any(polarities<0,1))
    checks.status(checks.discovery_count>0) = "conflict";
    return
end
k = find(checks.status=="confirmed",1);
if isempty(k), return, end
candidate = struct('delay_sec',checks.delay_sec(k),'pairs',names(methods(k,:)), ...
    'discovery_count',checks.discovery_count(k),'validation_count',checks.validation_count(k));
end

function groups = clusters(lag,signs,radius)
% Each row contains a median, two polarities and a count. With at most
% ten observations, enumerate contiguous runs so the median may lie
% between measured lags. Count only runs containing all their neighbors.
groups = zeros(0,4);
patterns = unique(signs,'rows');
for p = 1:size(patterns,1)
    x = sort(lag(all(signs==patterns(p,:),2)));
    for first = 1:numel(x)-3
        for last = first+3:numel(x)
            center = median(x(first:last));
            members = abs(x-center)<=radius;
            if members(first) && members(last) && nnz(members)==last-first+1
                groups(end+1,:) = [center patterns(p,:) nnz(members)]; %#ok<AGROW>
            end
        end
    end
end
end

function [delay,r] = peak_grid(peaks,names)
id = 'select_wide_offset:InvalidPeaks';
assert(istable(peaks) && all(ismember({'window','pair','delay_sec','peak_r'}, ...
    peaks.Properties.VariableNames)),id,'Expected a table of physiological peaks.')
for key = ["window","delay_sec","peak_r"]
    v = peaks.(key);
    assert(isnumeric(v) && isreal(v) && iscolumn(v) && ~any(isinf(v)),id, ...
        'Window, delay and correlation must be real numeric columns.')
end
assert(iscolumn(peaks.pair) && (isstring(peaks.pair) || iscellstr(peaks.pair)) && ...
    all(ismember(peaks.window,1:20)) && all(ismember(string(peaks.pair),names)) && ...
    ~any(abs(peaks.peak_r)>1),id,'Invalid window, physiological method or correlation.')
[~,p] = ismember(string(peaks.pair),names);
delay = nan(20,numel(names));
r = delay;
index = sub2ind(size(delay),double(peaks.window),p);
assert(numel(unique(index))==height(peaks),id,'Expected at most one peak per method and window.')
delay(index) = peaks.delay_sec;
r(index) = peaks.peak_r;
end
