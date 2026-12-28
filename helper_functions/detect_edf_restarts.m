function [restarts,flatlines,observed] = detect_edf_restarts(segments,edf,header,signal_headers,signals,trigger_mode)
%DETECT_EDF_RESTARTS Locate synchronous flatlines on the original EDF leads.
% All seconds are relative to the first paired EDF pulse. Flat intervals
% include the first constant sample and exclude the first recovered sample.
% Inside one trigger segment the gap is the clinical outage alone. Across
% two segments, retain the separate times of the matched trigger gap.
% Candidate boundaries alone never establish an offset change.
% OBSERVED records all shared holds of at least one second. Only holds
% with synchronized edges and active flanks enter FLATLINES and the fit.
% In leading mode inspect only the measured pairs. A projected endpoint
% cannot extend the search or authorize a restart correction.
flatlines = zeros(0,2);
observed = table('Size',[0 3],'VariableTypes',{'double','double','string'}, ...
    'VariableNames',{'flat_start_sec','flat_end_sec','assessment'});
restarts = table('Size',[0 6],'VariableTypes',repmat("double",1,6), ...
    'VariableNames',{'before_segment','after_segment','flat_start_sec', ...
    'flat_end_sec','gap_start_sec','gap_end_sec'});
if ~any(strcmp(trigger_mode,{'continuous','leading'})) || height(segments)==0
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
if strcmp(trigger_mode,'leading')
    % In leading mode edf_end_sample includes the extrapolated tail.
    if ~ismember('last_pair_sec',segments.Properties.VariableNames) || ...
            ~positive_scalar(segments.last_pair_sec(end)), return, end
    stops(end) = min(stops(end),starts(end)+segments.last_pair_sec(end));
end
if any(~isfinite([starts;stops])) || any(starts<0 | stops>=duration | starts>=stops) || ...
        any(stops(1:end-1)>=starts(2:end))
    return
end
% The duration limit applies to the intersection of all 13 native
% intervals, independently of the timing and spacing of the DC pulses.
minimum_sec = 1;
signals = signals(index);
seeds = shared_runs(signals,rate,starts(1),stops(end),minimum_sec);
for k = 1:size(seeds,1)
    edges = nan(numel(required),2);
    active = false(numel(required),1);
    for c = 1:numel(required)
        [edges(c,:),active(c)] = native_edges(signals{c},rate(c),seeds(k,:),starts(1),stops(end));
    end
    flat = [max(edges(:,1)) min(edges(:,2))];
    if diff(flat)<minimum_sec, continue, end
    before = find(starts<flat(1),1,'last');
    after = find(stops>flat(2),1,'first');
    if isempty(before) || isempty(after), continue, end
    assessment = "synchronous";
    if any(max(edges)-min(edges)>1)
        assessment = "different onset or recovery";
    elseif ~all(active)
        assessment = "insufficient flank activity";
    end
    observed(end+1,:) = {flat(1)-starts(1),flat(2)-starts(1),assessment}; %#ok<AGROW>
    if assessment~="synchronous", continue, end
    flatlines(end+1,:) = flat-starts(1); %#ok<AGROW>
    if strcmp(trigger_mode,'leading'), continue, end
    if before==after
        relative_gap = flat-starts(1);
    else
        gap = [stops(before) starts(after)];
        overlap = min(flat(2),gap(2))-max(flat(1),gap(1));
        if after~=before+1 || overlap<=0
            warning('detect_edf_restarts:AmbiguousGap', ...
                ['Shared EDF flatline %.3f to %.3f s does not overlap ' ...
                 'exactly one matched trigger gap. No offset change proposed.'], ...
                flat(1)-starts(1),flat(2)-starts(1))
            continue
        end
        % Use the same integer sample differences as recording_physiology_windows.
        gap_samples = [double(segments.edf_end_sample(before)) double(segments.edf_start_sample(after))];
        relative_gap = (gap_samples-double(segments.edf_start_sample(1)))/edf.trigger_Fs;
        % Several outages inside the same unmatched interval can identify
        % only one timing change. Keep the physical runs in flatlines.
        if ~isempty(restarts) && restarts.before_segment(end)==before && restarts.after_segment(end)==after
            restarts.flat_end_sec(end) = flat(2)-starts(1);
            continue
        end
    end
    restarts(end+1,:) = num2cell([before after flat-starts(1) relative_gap]); %#ok<AGROW>
end
end

function ok = positive_scalar(x)
ok = isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x) && x>0;
end

function runs = shared_runs(signals,rate,start,stop,minimum_sec)
fs = rate(1);
first = 1+ceil(start*fs);
last = floor(stop*fs);
same = false(max(0,last-first),1);
block = 300*fs;
for a = first:block:last-1
    b = min(last,a+block);
    keep = true(b-a,1);
    for c = 1:numel(rate)
        factor = rate(c)/fs;
        x = signals{c}(1+(a-1)*factor:b*factor);
        x = reshape(x,factor,[]);
        constant = all(x==x(1,:),1) & isfinite(x(1,:));
        keep = keep & (constant(1:end-1) & constant(2:end) & x(1,1:end-1)==x(1,2:end)).';
        if ~any(keep), break, end
    end
    same(a-first+1:b-first) = keep;
end
% Join runs across blocks. Index i denotes equality of samples i and i+1.
edges = diff([false;same;false]);
frames = [find(edges==1)-1 find(edges==-1)];
% A native ECG interval can start and end between scalp frames. Retain
% one frame of slack here, then enforce the exact duration on native edges.
keep = diff(frames,1,2)>=minimum_sec*fs-1;
runs = (frames(keep,:)+first-1)/fs;
end

function [edge,active] = native_edges(x,fs,seed,start,stop)
% Extend each side from the shared samples to this lead's actual edge.
% Allow a fractional frame plus the one-second lead synchrony tolerance.
edge = seed;
active = true;
limits = [1+ceil(start*fs) 1+floor(stop*fs)];
for side = 1:2
    direction = 2*side-3;
    inner = round(seed(side)*fs)+(side==1);
    idx = inner+direction*(1:fs+fs/256);
    idx = idx(idx>=limits(1) & idx<=limits(2));
    change = find(x(idx)~=x(inner),1);
    if isempty(change)
        % This lead was already flat or has yet to recover. Its observed
        % extent suffices to locate the intersection with the other leads.
        edge(side) = seed(side)+direction*numel(idx)/fs;
        active = false;
        continue
    end
    edge(side) = (idx(change)-(side-1))/fs;
    flank = idx(change)+direction*(0:fs-1);
    if min(flank)<limits(1) || max(flank)>limits(2)
        active = false;
        continue
    end
    y = x(flank);
    if any(~isfinite(y)) || all(y==y(1)), active = false; end
end
end
