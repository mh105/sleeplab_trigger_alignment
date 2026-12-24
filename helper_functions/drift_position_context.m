function context = drift_position_context(probe,segment,edf,header,signal_headers,signals,shapes)
%DRIFT_POSITION_CONTEXT Summarize optional EDF traces after timing selection.
% Keep native sample times relative to the first matched EDF trigger. No
% position event, movement amplitude or template score changes the fit.
origin = (segment.edf_start_sample-1)/edf.trigger_Fs;
limits = origin+probe.interval_sec;
labels = lower(strtrim(string({signal_headers.signal_labels})));
duration = numel(edf.DC_trace)/edf.trigger_Fs;
[context.position_sec,context.position,rate] = trace( ...
    find(ismember(labels,["pos.","pos","position"])),header,signal_headers, ...
    signals,duration,origin,limits);
[context.movement_sec,context.movement] = trace( ...
    find(ismember(labels,["mvmt","movement"])),header,signal_headers, ...
    signals,duration,origin,limits);
context.transitions = compare_shapes(context.position_sec,context.position, ...
    rate,probe.candidate.center_sec,shapes);
end

function [t,x,rate] = trace(i,header,meta,signals,duration,origin,limits)
t = zeros(0,1);
x = zeros(0,1);
rate = NaN;
if ~isscalar(i) || i>numel(signals) || ~isnumeric(signals{i}) || ...
        ~isreal(signals{i}) || ~isvector(signals{i})
    return
end
n = meta(i).samples_in_record;
if ~isnumeric(n) || ~isreal(n) || ~isscalar(n) || ~isfinite(n) || n<=0 || n~=fix(n)
    return
end
rate = n/header.data_record_duration;
if ~isfinite(rate) || rate<=0 || abs(numel(signals{i})-duration*rate)>1e-6
    return
end
idx = (max(0,ceil(limits(1)*rate)):min(numel(signals{i})-1,floor(limits(2)*rate)))';
data = double(signals{i}(1+idx));
if ~any(isfinite(data)), return, end
t = idx/rate-origin;
x = data(:);
x(~isfinite(x)) = NaN;
end

function events = compare_shapes(t,x,rate,center,shapes)
events = table('Size',[0 8],'VariableTypes',[repmat("double",1,7),"logical"], ...
    'VariableNames',{'time_sec','from_code','to_code','n_before','n_after', ...
    'edf_r','hd_r','advisory'});
if isempty(x), return, end
% Require 30 s in each state. Skip brief intermediate codes while turning,
% but never infer a transition across missing samples or prolonged motion.
edges = [1; find(diff(x)~=0)+1; numel(x)+1];
stable = find(diff(edges)>=30*rate & isfinite(x(edges(1:end-1))));
for j = 2:numel(stable)
    a = edges(stable(j-1));
    b = edges(stable(j-1)+1);
    c = edges(stable(j));
    d = edges(stable(j)+1);
    if x(a)==x(c) || c-b>30*rate || any(~isfinite(x(b:c-1))), continue, end
    events(end+1,:) = {t(c),x(a),x(c),0,0,NaN,NaN,false}; %#ok<AGROW>
    if abs(t(c)-center)>180, continue, end
    % Use only accepted complexes from these stable runs, within three
    % minutes of the turn. Exclude 15 s next to either side of the turn.
    q = shapes.time_sec;
    before = q>=max(t(a),t(c)-180) & q<t(b)-15;
    after = q>=t(c)+15 & q<min(t(d-1)+1/rate,t(c)+180);
    events.n_before(end) = nnz(before);
    events.n_after(end) = nnz(after);
    if min(nnz(before),nnz(after))<10, continue, end
    events.edf_r(end) = similarity(shapes.edf,before,after);
    events.hd_r(end) = similarity(shapes.hd,before,after);
    events.advisory(end) = events.edf_r(end)<0.95 || events.hd_r(end)<0.95;
end
end

function r = similarity(x,before,after)
% Compare medians of normalized beats within the same lead.
a = median(x(before,:),1);
b = median(x(after,:),1);
matrix = corrcoef(a,b);
r = matrix(1,2);
end
