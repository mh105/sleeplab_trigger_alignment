function [restarts,flatlines] = detect_edf_restarts(segments,edf,header,signal_headers,signals,trigger_mode)
%DETECT_EDF_RESTARTS Locate synchronous flatlines on the original EDF leads.
% All seconds are relative to the first paired EDF pulse. Flat intervals
% include the first constant sample and exclude the first recovered sample.
% Inside one trigger segment the gap is the clinical outage alone. Across
% two segments, retain the separate times of the matched trigger gap.
% Candidate boundaries alone never establish an offset change.
% FLATLINES preserves every physical outage, even when several share a gap.
% In leading mode report observations only. There is no paired clock to
% anchor a restart in the projected interval.
flatlines = zeros(0,2);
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
if any(~isfinite([starts;stops])) || any(starts<0 | stops>=duration | starts>=stops) || ...
        any(stops(1:end-1)>=starts(2:end))
    return
end
% Search all leads jointly. The shortest observable flatline consists of
% two equal successive samples on the slowest grid. Include every native
% ECG sample, even when it falls between successive scalp samples.
signals = signals(index);
seeds = shared_runs(signals,rate,starts(1),stops(end));
if isempty(seeds), return, end
scale = scalp_scale(signal_headers(index(1:end-1)));
for k = 1:size(seeds,1)
    edges = nan(numel(required),2);
    for c = 1:numel(required)
        edges(c,:) = native_edges(signals{c},rate(c),seeds(k,:),starts(1),stops(end));
        if any(~isfinite(edges(c,:))), break, end
    end
    if any(~isfinite(edges),'all') || any(max(edges)-min(edges)>1)
        continue
    end
    flat = [max(edges(:,1)) min(edges(:,2))];
    if ~isempty(scale) && ~working_scalp(signals,edf.Fs,edges,flat,scale)
        continue
    end
    before = find(starts<flat(1),1,'last');
    after = find(stops>flat(2),1,'first');
    if isempty(before) || isempty(after), continue, end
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

function runs = shared_runs(signals,rate,start,stop)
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
runs = ([find(edges==1)-1 find(edges==-1)]+first-1)/fs;
end

function edge = native_edges(x,fs,seed,start,stop)
% Extend each side from the shared samples to this lead's actual edge.
% One extra native sample on each end accommodates a fractional ECG frame.
edge = [NaN NaN];
for side = 1:2
    direction = 2*side-3;
    inner = round(seed(side)*fs)+(side==1);
    idx = inner+direction*(1:fs+2);
    idx = idx(idx>=1 & idx<=numel(x));
    change = find(x(idx)~=x(inner),1);
    if isempty(change), return, end
    flank = idx(change)+direction*(0:fs-1);
    if min(flank)<1+ceil(start*fs) || max(flank)>1+floor(stop*fs), return, end
    y = x(flank);
    if any(~isfinite(y)) || all(y==y(1)), return, end
    edge(side) = (idx(change)-(side-1))/fs;
end
end

function scale = scalp_scale(h)
% Use the same one-code clipping tolerance as measure_physiology_lags.
scale = [];
if ~all(isfield(h,{'physical_min','physical_max','digital_min','digital_max'})), return, end
lo = [h.physical_min]';
hi = [h.physical_max]';
span = [h.digital_max]'-[h.digital_min]';
if numel(lo)~=numel(h) || numel(hi)~=numel(h) || numel(span)~=numel(h) || ...
        any(~isfinite([lo;hi;span])) || any(hi<=lo | span<=0)
    return
end
step = (hi-lo)./span;
scale = [lo+1.1*step hi-1.1*step step];
end

function ok = working_scalp(signals,fs,edges,flat,scale)
% A saturated montage or a single common trace repeated on every scalp
% channel also creates many exact plateaus. Check spatial variation in
% the same one-second flanks, independent of the length of the freeze.
n = size(scale,1);
level = zeros(n,1);
for c = 1:n
    level(c) = signals{c}(1+ceil(flat(1)*fs));
end
ok = false;
if all(level<=scale(:,1) | level>=scale(:,2)), return, end
samples = zeros(n,fs);
for a = [floor(min(edges(:,1))*fs)-fs ceil(max(edges(:,2))*fs)]
    for c = 1:n
        samples(c,:) = signals{c}(a+(1:fs));
    end
    spread = max(samples,[],1)-min(samples,[],1);
    % Subtracting converted voltages can put a one-code difference just
    % above one step. Restore integer distances on a common ADC grid.
    step = max(scale(:,3));
    if all(scale==scale(1,:),'all')
        spread = round(spread/step)*step;
    end
    if ~all(isfinite(samples),'all') || median(spread)<=step, return, end
end
ok = true;
end
