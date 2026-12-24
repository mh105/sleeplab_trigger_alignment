function restarts = detect_edf_restarts(segments,edf,header,signal_headers,signals,trigger_mode)
%DETECT_EDF_RESTARTS Identify shared clinical flatlines at matched segment gaps.
% All seconds are relative to the first paired EDF pulse. Flat intervals
% include the first constant sample and exclude the first recovered sample.
% Candidate boundaries alone never establish an offset change.
restarts = table('Size',[0 6],'VariableTypes',repmat("double",1,6), ...
    'VariableNames',{'before_segment','after_segment','flat_start_sec', ...
    'flat_end_sec','gap_start_sec','gap_end_sec'});
if ~strcmp(trigger_mode,'continuous') || height(segments)<2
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
if any(~isfinite([starts;stops])) || any(starts<0 | stops>=duration | starts>=stops)
    return
end
for s = 1:height(segments)-1
    gap = [stops(s) starts(s+1)];
    if diff(gap)<=0, continue, end
    % Any continuous run covering 80% of the gap must contain its midpoint.
    % Search outwards because the clinical channels can stop before the DC
    % line or resume after it. Never span another matched segment boundary.
    bounds = [starts(s) stops(s+1)];
    edges = nan(numel(required),2);
    for c = 1:numel(required)
        edges(c,:) = flat_run(signals{index(c)},rate(c),mean(gap),bounds);
        if any(~isfinite(edges(c,:))), break, end
    end
    if any(~isfinite(edges),'all') || any(max(edges)-min(edges)>1)
        continue
    end
    flat = [max(edges(:,1)) min(edges(:,2))];
    overlap = min(flat(2),gap(2))-max(flat(1),gap(1));
    if diff(flat)>=60 && overlap>=0.8*diff(gap)
        % Use the same integer sample differences as recording_physiology_windows.
        gap_samples = [double(segments.edf_end_sample(s)) double(segments.edf_start_sample(s+1))];
        relative_gap = (gap_samples-double(segments.edf_start_sample(1)))/edf.trigger_Fs;
        restarts(end+1,:) = num2cell([s s+1 flat-starts(1) relative_gap]); %#ok<AGROW>
    end
end
end

function ok = positive_scalar(x)
ok = isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x) && x>0;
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
