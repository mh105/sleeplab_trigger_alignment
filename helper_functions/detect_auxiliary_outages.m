function outages = detect_auxiliary_outages(segments,edf,header,signal_headers,signals,trigger_mode,trigger_label)
%DETECT_AUXILIARY_OUTAGES Find isolated DC outages between paired segments.
% Use the original physical EDF traces and each lead's native calibration.
% A missing pulse by itself says nothing about which clock changed. Require
% the selected trigger and at least three other auxiliary inputs to share
% one digital-zero interval, while all direct clinical leads keep varying.
% The returned [start,end) seconds use the first paired EDF pulse as zero.
% The caller must independently check HD events and the trigger clocks.
outages = table('Size',[0 5],'VariableTypes',repmat("double",1,5), ...
    'VariableNames',{'before_segment','after_segment','flat_start_sec', ...
    'flat_end_sec','auxiliary_count'});
if ~strcmp(trigger_mode,'continuous') || height(segments)<2, return, end
if ~all(isfield(edf,{'trigger_Fs','Fs','DC_trace'})) || ...
        ~positive_scalar(edf.trigger_Fs) || ~isequal(edf.Fs,256) || ...
        ~isfield(header,'data_record_duration') || ~positive_scalar(header.data_record_duration) || ...
        ~all(isfield(signal_headers,{'signal_labels','samples_in_record','physical_dimension', ...
        'physical_min','physical_max','digital_min','digital_max'})) || ...
        ~iscell(signals) || numel(signals)~=numel(signal_headers) || ...
        ~(isStringScalar(trigger_label) || (ischar(trigger_label) && isrow(trigger_label)))
    return
end
trigger = string(trigger_label);
clinical = ["Fp1","Fp2","F3","F4","C3","C4","O1","O2","M1","M2","E1","E2","ECG II"];
bank = ["PAP Pres","PAP Pt Flo","PAP TV","PAP Leak","Oral-CO2","TcCO2","TcSpO2","TcPPG"];
labels = {signal_headers.signal_labels};
if ismissing(trigger) || strlength(strtrim(trigger))==0 || any(strcmpi(trigger,clinical))
    return
end
% The trigger can occupy a differently named socket. Require every
% recorded member of the known bank to agree and count each only once.
present = arrayfun(@(name) any(strcmp(labels,name)),bank);
aux = [trigger bank(present & bank~=trigger)];
if numel(aux)<4, return, end
required = [aux clinical];
duration = numel(edf.DC_trace)/edf.trigger_Fs;
index = zeros(size(required));
fs = zeros(size(required));
for j = 1:numel(required)
    k = find(strcmp(labels,required(j)));
    if ~isscalar(k) || ~isnumeric(signals{k}) || ~isreal(signals{k}) || ...
            ~isvector(signals{k}) || ~positive_scalar(signal_headers(k).samples_in_record)
        return
    end
    index(j) = k;
    fs(j) = signal_headers(k).samples_in_record/header.data_record_duration;
    if fs(j)<2 || fs(j)~=fix(fs(j)) || numel(signals{k})~=duration*fs(j), return, end
    if j>numel(aux)
        unit = signal_headers(k).physical_dimension;
        if ~(ischar(unit) || isStringScalar(unit)) || ~strcmp(strtrim(unit),'uV') || ...
                mod(fs(j),edf.Fs)~=0 || (required(j)~="ECG II" && fs(j)~=edf.Fs)
            return
        end
    end
end
starts = (double(segments.edf_start_sample)-1)/edf.trigger_Fs;
stops = (double(segments.edf_end_sample)-1)/edf.trigger_Fs;
if fs(1)~=edf.trigger_Fs || any(~isfinite([starts;stops])) || ...
        any(starts<0 | stops>=duration | starts>=stops) || any(stops(1:end-1)>=starts(2:end))
    return
end
for s = 1:height(segments)-1
    gap = [stops(s) starts(s+1)];
    if diff(gap)<=10, continue, end
    % The trigger interval includes the normal wait for the next pulse.
    % The actual outage need only enclose the missing pulse(s).
    edges = nan(numel(aux),2);
    for j = 1:numel(aux)
        k = index(j);
        edges(j,:) = zero_run(signals{k},signal_headers(k),fs(j),gap);
        if any(~isfinite(edges(j,:))), break, end
    end
    if any(~isfinite(edges),'all') || any(max(edges)-min(edges)>0.25), continue, end
    flat = [max(edges(:,1)) min(edges(:,2))];
    if diff(flat)<10, continue, end
    % A clinical outage anywhere between the two anchors rules out using
    % this interval as a continuous clinical clock, even if its edges
    % differ from the auxiliary outage.
    if ~all(arrayfun(@(j) varying(signals{index(j)},fs(j),gap),numel(aux)+1:numel(required)))
        continue
    end
    outages(end+1,:) = num2cell([s s+1 flat-starts(1) numel(aux)]); %#ok<AGROW>
end
end

function ok = positive_scalar(x)
ok = isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x) && x>0;
end

function bounds = zero_run(x,h,fs,gap)
% Digital zero is often a nonzero physical value. Use the same linear
% calibration as SleepEEG_loadedf and allow roundoff below half a count.
bounds = [NaN NaN];
limits = {h.digital_min,h.digital_max,h.physical_min,h.physical_max};
if ~all(cellfun(@(v) isnumeric(v) && isreal(v) && isscalar(v) && isfinite(v),limits)) || ...
        h.digital_min>=0 || h.digital_max<=0 || h.physical_min==h.physical_max
    return
end
zero = (-h.digital_min)/(h.digital_max-h.digital_min)*(h.physical_max-h.physical_min)+h.physical_min;
step = abs((h.physical_max-h.physical_min)/(h.digital_max-h.digital_min));
offset = floor(gap(1)*fs);
y = x(offset+1:ceil(gap(2)*fs));
z = abs(double(y(:))-zero)<step/2;
first = find(z & ~[false;z(1:end-1)])-1;
stop = find(z & ~[z(2:end);false]);
hit = find(stop-first>=10*fs);
if ~isscalar(hit), return, end
lo = offset+first(hit);
hi = offset+stop(hit);
if lo<=gap(1)*fs || hi>=gap(2)*fs || lo<fs || hi+fs>numel(x) || ...
        any(x(lo+1:hi)~=x(lo+1))
    return
end
for i = [lo-fs hi]
    flank = x(i+(1:fs));
    if any(~isfinite(flank)) || all(flank==flank(1)), return, end
end
bounds = [lo hi]/fs;
end

function ok = varying(x,fs,gap)
% Reject nonfinite samples or any full second stuck at a constant code.
% Overlap blocks to catch a flatline straddling a block boundary.
ok = false;
last = ceil(gap(2)*fs);
block = 300*fs;
for first = 1+floor(gap(1)*fs):block:last
    y = x(first:min(last,first+block+fs-2));
    cuts = find(y(1:end-1)~=y(2:end));
    if any(~isfinite(y)) || any(diff([0;cuts(:);numel(y)])>=fs), return, end
end
ok = true;
end
