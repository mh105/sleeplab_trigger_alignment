function [restarts,flatlines] = detect_edf_restarts(segments,edf,header,signal_headers,signals,trigger_mode)
%DETECT_EDF_RESTARTS Locate synchronous flatlines on the original EDF leads.
% All seconds are relative to the first paired EDF pulse. Flat intervals
% include the first constant sample and exclude the first recovered sample.
% Inside one trigger segment the gap is the clinical outage alone. Across
% two segments, retain the separate times of the matched trigger gap.
% Candidate boundaries alone never establish an offset change.
% FLATLINES preserves the shared physical intervals even when an individual
% run covers too little of a trigger gap to propose an ordinary restart.
flatlines = zeros(0,2);
restarts = table('Size',[0 6],'VariableTypes',repmat("double",1,6), ...
    'VariableNames',{'before_segment','after_segment','flat_start_sec', ...
    'flat_end_sec','gap_start_sec','gap_end_sec'});
if ~strcmp(trigger_mode,'continuous') || height(segments)==0
    return
end
if ~all(isfield(edf,{'trigger_Fs','Fs','DC_trace'})) || ...
        ~positive_scalar(edf.trigger_Fs) || ~isequal(edf.Fs,256) || ...
        ~isfield(header,'data_record_duration') || ~positive_scalar(header.data_record_duration) || ...
        ~all(isfield(signal_headers,{'signal_labels','samples_in_record','physical_dimension'}))
    return
end
duration = numel(edf.DC_trace)/edf.trigger_Fs;
required = ["Fp1","Fp2","F3","F4","C3","C4","O1","O2","M1","M2","E1","E2","ECG II"];
labels = {signal_headers.signal_labels};
index = zeros(size(required));
rate = zeros(size(required));
for c = 1:numel(required)
    i = find(strcmp(labels,required(c)));
    if ~isscalar(i) || i>numel(signals) || ~isnumeric(signals{i}) || ...
            ~isreal(signals{i}) || ~isvector(signals{i})
        return
    end
    n = signal_headers(i).samples_in_record;
    unit = signal_headers(i).physical_dimension;
    if ~positive_scalar(n) || n~=fix(n) || ...
            ~(ischar(unit) || isStringScalar(unit)) || ~strcmp(strtrim(unit),'uV')
        return
    end
    index(c) = i;
    rate(c) = n/header.data_record_duration;
    if mod(rate(c),edf.Fs)~=0 || (required(c)~="ECG II" && rate(c)~=edf.Fs) || ...
            numel(signals{i})~=duration*rate(c)
        return
    end
end

starts = (double(segments.edf_start_sample)-1)/edf.trigger_Fs;
stops = (double(segments.edf_end_sample)-1)/edf.trigger_Fs;
if any(~isfinite([starts;stops])) || any(starts<0 | stops>=duration | starts>=stops) || ...
        any(stops(1:end-1)>=starts(2:end))
    return
end
min_duration = 10;
% Every qualifying flatline must also occur on the first required lead.
% Scan it once, then check the other leads only around those runs.
seeds = constant_runs(signals{index(1)},rate(1),min_duration);
for k = 1:size(seeds,1)
    seed = seeds(k,:);
    if seed(2)<=starts(1) || seed(1)>=stops(end), continue, end
    % Allow one second of edge disagreement and one second of active
    % signal on each flank. The midpoint lies inside every qualifying run.
    bounds = [max(starts(1),seed(1)-2) min(stops(end),seed(2)+2)];
    edges = nan(numel(required),2);
    for c = 1:numel(required)
        edges(c,:) = flat_run(signals{index(c)},rate(c),mean(seed),bounds);
        if any(~isfinite(edges(c,:))), break, end
    end
    if any(~isfinite(edges),'all') || any(max(edges)-min(edges)>1)
        continue
    end
    flat = [max(edges(:,1)) min(edges(:,2))];
    if diff(flat)<min_duration, continue, end
    before = find(starts<flat(1),1,'last');
    after = find(stops>flat(2),1,'first');
    if isempty(before) || isempty(after), continue, end
    flatlines(end+1,:) = flat-starts(1); %#ok<AGROW>
    if before==after
        relative_gap = flat-starts(1);
    else
        gap = [stops(before) starts(after)];
        overlap = min(flat(2),gap(2))-max(flat(1),gap(1));
        if after~=before+1 || overlap<0.8*diff(gap)
            warning('detect_edf_restarts:AmbiguousGap', ...
                ['Shared EDF flatline %.3f to %.3f s does not uniquely cover ' ...
                 'at least 80%% of one matched trigger gap. No offset change proposed.'], ...
                flat(1)-starts(1),flat(2)-starts(1))
            continue
        end
        % Use the same integer sample differences as recording_physiology_windows.
        gap_samples = [double(segments.edf_end_sample(before)) double(segments.edf_start_sample(after))];
        relative_gap = (gap_samples-double(segments.edf_start_sample(1)))/edf.trigger_Fs;
    end
    restarts(end+1,:) = num2cell([before after flat-starts(1) relative_gap]); %#ok<AGROW>
end
end

function ok = positive_scalar(x)
ok = isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x) && x>0;
end

function runs = constant_runs(x,fs,min_duration)
% A change between samples i and i+1 is an edge at i/fs. Carry the last
% edge across blocks. Runs touching either recording end lack a flank.
runs = zeros(0,2);
block = 300*fs;
previous = 0;
for first = 1:block:numel(x)-1
    y = x(first:min(numel(x),first+block));
    changes = find(y(1:end-1)~=y(2:end));
    edges = [previous; first-1+changes(:)];
    keep = find(diff(edges)>=min_duration*fs & edges(1:end-1)>0);
    if ~isempty(keep)
        runs = [runs; [edges(keep) edges(keep+1)]/fs]; %#ok<AGROW>
    end
    previous = edges(end);
end
end

function edges = flat_run(x,fs,center,bounds)
edges = [NaN NaN];
mid = 1+floor(center*fs);
limits = 1+[ceil(bounds(1)*fs) floor(bounds(2)*fs)];
if limits(1)<1 || limits(2)>numel(x) || mid<=limits(1) || mid>=limits(2) || ...
        ~isfinite(x(mid)) || x(mid-1)~=x(mid) || x(mid+1)~=x(mid)
    return
end
% Bound temporary arrays even for an entire night of dead channels.
for side = 1:2
    direction = 2*side-3;
    span = abs(limits(side)-mid);
    block = 60*fs;
    for offset = 1:block:span
        idx = mid+direction*(offset:min(span,offset+block-1));
        change = find(x(idx)~=x(mid),1);
        if isempty(change), continue, end
        % An isolated edge, a change of constant level or missing samples
        % cannot establish a working lead on this side of the flatline.
        flank = idx(change)+direction*(0:fs-1);
        if abs(flank(end)-mid)>span, return, end
        y = x(flank);
        if any(~isfinite(y)) || all(y==y(1)), return, end
        edges(side) = (idx(change)-(side-1))/fs;
        break
    end
    if ~isfinite(edges(side)), return, end
end
end
