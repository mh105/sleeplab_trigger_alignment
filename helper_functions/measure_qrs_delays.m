function [beats,shapes] = measure_qrs_delays(segment,eeg_input,edf_input,header,signal_headers, ...
    signals,~,delivered,interval_sec,lag_sec,polarity)
%MEASURE_QRS_DELAYS Refine a timing change with individual ECG complexes.
% Times and bounds are seconds from this segment's first EDF trigger.
% A positive delay means HD is late. LAG_SEC is one fixed estimate from
% the flanks (zero on delivered samples). Never move the search to follow
% the fitted transition or the previous beat. As in measure_physiology_lags,
% native Lm and Rm are independent of scalp channel overrides.
% Optional SHAPES holds only accepted, polarity-consistent QRS complexes
% for transient use in the position diagnostic. Never save these on probes.
beats = table(zeros(0,1),zeros(0,1),zeros(0,1),strings(0,1), ...
    'VariableNames',{'time_sec','delay_sec','peak_r','status'});
shapes = struct('time_sec',zeros(0,1),'edf',[],'hd',[]);
e = find(strcmp({signal_headers.signal_labels},'ECG II'));
if ~isscalar(e) || ~ismember(polarity,[-1 1]) || ~isfinite(lag_sec)
    return
end
meta = signal_headers(e);
er = meta.samples_in_record/header.data_record_duration;
if ~isfinite(er) || er < edf_input.Fs || mod(er,edf_input.Fs) ~= 0 || ...
        ~strcmp(strtrim(meta.physical_dimension),'uV') || e > numel(signals) || ...
        numel(signals{e}) ~= numel(edf_input.DC_trace)*er/edf_input.trigger_Fs
    return
end
origin = (segment.edf_start_sample-1)/edf_input.trigger_Fs;
duration = (segment.edf_end_sample-segment.edf_start_sample)/edf_input.trigger_Fs;
lo = max(0,interval_sec(1));
hi = min(duration,interval_sec(2));
if isempty(delivered)
    labels = {eeg_input.EEG.chanlocs.labels};
    lm = find(strcmp(labels,'Lm'));
    rm = find(strcmp(labels,'Rm'));
    if ~isscalar(lm) || ~isscalar(rm)
        return
    end
    [offset,hr] = hd_sample_map(segment,duration);
    if isfield(edf_input,'wide_outage_sec')
        gap = edf_input.wide_outage_sec;
        assert(origin+hi<=gap(1) || origin+lo>=gap(2), ...
            'measure_qrs_delays:Outage','A QRS probe cannot cross the clinical outage.')
        if origin+lo>=gap(2)
            offset = offset+hr*edf_input.coarse_sec;
        end
    end
    first = segment.eeg_start_sample;
    bounds = [0 segment.eeg_end_sample-first];
    data = eeg_input.EEG.data;
    rows = [lm rm];
else
    rows = find(strcmp(delivered.labels,'Lm-Rm'));
    if ~isscalar(rows)
        return
    end
    data = delivered.data;
    first = 1;
    offset = 0;
    hr = edf_input.Fs;
    % Same mask as the delivered full-window check, including filter edges.
    bounds = delivered.valid_range(:).'-1+[60 -60]*hr;
end
% Intersect each sample clock with the requested interval before filtering.
e0 = ceil((origin+lo)*er);
e1 = min(numel(signals{e})-1,floor((origin+hi)*er));
h0 = max(bounds(1),ceil(offset+lo*hr));
h1 = min(bounds(2),floor(offset+hi*hr));
padding = 3;
if min((e1-e0)/er,(h1-h0)/hr) < 2*padding+1
    return
end
ecg = double(signals{e}(1+(e0:e1)));
ecg = ecg(:);
hd = double(data(rows,first+(h0:h1)));
if numel(rows)==2
    hd = hd(1,:)-hd(2,:);
end
hd = hd(:);
step = (meta.physical_max-meta.physical_min)/(meta.digital_max-meta.digital_min);
clipped = ecg <= meta.physical_min+1.1*step | ecg >= meta.physical_max-1.1*step;
width = 65;     % ms on either side of the ECG fiducial
limit = 90;     % ms of local search on either side of the fixed lag
[ecg,ebad] = bandpass_qrs(ecg,er,clipped,padding+width/1000);
[hd,hbad] = bandpass_qrs(hd,hr,false(size(hd)),padding+(width+limit)/1000);
if all(ebad) || all(hbad)
    return
end

% Detect peaks from EDF alone. Use the dominant deflection of this lead
% and an amplitude threshold relative to its local noise and QRS scale.
tails = prctile(ecg(~ebad),[0.5 99.5]);
direction = 1;
if abs(tails(1)) > abs(tails(2))
    direction = -1;
end
threshold = max(4*median(abs(ecg(~ebad))),0.4*max(abs(tails)));
if threshold < 1e-6
    return
end
[~,idx] = findpeaks(direction*ecg,'MinPeakHeight',threshold, ...
    'MinPeakDistance',round(0.4*er));
idx = idx(idx>1 & idx<numel(ecg));
idx = idx(:);
fraction = (ecg(idx+1)-ecg(idx-1))./(2*(2*ecg(idx)-ecg(idx-1)-ecg(idx+1)));
t = (e0+idx-1+fraction)/er-origin;
pos = 1+round(offset+hr*(t+lag_sec)-h0);
keep = isfinite(t) & pos>=1 & pos<=numel(hd);
idx = idx(keep);
pos = pos(keep);
t = t(keep);
if isempty(t)
    return
end
beats = table(t,nan(size(t)),nan(size(t)),repmat("bad signal",size(t)), ...
    'VariableNames',beats.Properties.VariableNames);
good = find(~ebad(idx) & ~hbad(pos));
if isempty(good)
    return
end

% Compare each 130 ms QRS to all shifts on a common 1 ms grid. Quadratic
% interpolation of the correlation peak resolves fractional milliseconds.
ms = -width:width;
edf = interp1((e0:e1)'/er-origin,ecg,t(good)+ms/1000);
target = interp1(((h0:h1)'-offset)/hr,hd,t(good)+lag_sec+ ...
    (-width-limit:width+limit)/1000);
edf = unit_rows(edf);
corr = zeros(numel(good),2*limit+1);
for shift = 1:size(corr,2)
    corr(:,shift) = sum(edf.*unit_rows(target(:,shift+(0:2*width))),2);
end
[~,i] = max(abs(corr),[],2);
n = numel(good);
ix = (1:n)' + n*(i-1);
r = corr(ix);
beats.peak_r(good) = r;
peaks = islocalmax(abs(corr),2);
near = peaks & abs((1:size(corr,2))-i)>15;
ambiguous = any(near & abs(corr)>=0.90*abs(r),2);
edge = i==1 | i==size(corr,2);
beats.status(good) = "weak";
beats.status(good(ambiguous)) = "ambiguous";
beats.status(good(edge)) = "search limit";
beats.status(good(sign(r)~=polarity)) = "polarity mismatch";
strong = ~edge & ~ambiguous & polarity*r>=0.70;
beats.status(good(strong)) = "insufficient template";
if nnz(strong)<5
    return
end
ix = ix(strong);
fraction = (corr(ix+n)-corr(ix-n))./(2*(2*corr(ix)-corr(ix+n)-corr(ix-n)));
delay = lag_sec+(i(strong)-1-limit+fraction)/1000;
rows = good(strong);
beats.delay_sec(rows) = delay;

% Check morphology separately in each lead, using the measured shift only
% to gather the HD shapes. Templates never determine the reported lag.
e_shape = edf(strong,:);
h_shape = unit_rows(target(ix+n*(0:2*width)));
e_score = e_shape*unit_rows(median(e_shape,1))';
h_score = h_shape*unit_rows(median(h_shape,1))';
beats.status(rows) = "atypical QRS";
beats.status(rows(e_score>=0.90 & h_score>=0.80)) = "accepted";
beats.status(rows(~isfinite(delay) | abs(delay)>=physiology_search_seconds())) = "search limit";
if nargout>1
    use = beats.status(rows)=="accepted";
    shapes.time_sec = t(rows(use));
    shapes.edf = e_shape(use,:);
    shapes.hd = h_shape(use,:);
end
end

function [y,bad] = bandpass_qrs(x,rate,bad,guard)
% Replace invalid samples for filtering only. Exclude every candidate
% whose support or three seconds of filter padding touched such a sample.
bad = bad | ~isfinite(x);
x(bad) = 0;
[z,p,k] = butter(4,[5 30]/(rate/2),'bandpass');
[sos,g] = zp2sos(z,p,k);
y = filtfilt(sos,g,x);
n = ceil(rate*guard);
bad = movmax(double(bad),2*n+1)>0;
bad([1:n end-n+1:end]) = true;
end

function y = unit_rows(x)
y = x-mean(x,2);
y = y./max(vecnorm(y,2,2),eps);
end
