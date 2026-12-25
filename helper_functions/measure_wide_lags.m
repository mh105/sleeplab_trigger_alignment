function peaks = measure_wide_lags(segment,eeg_input,edf_input,header,signal_headers, ...
    signals,overrides,centers)
%MEASURE_WIDE_LAGS Find coarse HD delays for a possible EDF restart.
% CENTERS are seconds from this segment's first EDF trigger. Compare a
% fixed 60 s EDF window with every full-length HD window in the search.
% Positive delay means HD appears late. Keep failed rows in the table so
% missing evidence cannot increase the fraction of agreeing windows.

centers = centers(:);
pairs = physiology_pairs();
n = numel(centers);
np = numel(pairs);
peaks = table(repelem((1:n)',np,1),repmat(pairs(:),n,1), ...
    nan(n*np,1),nan(n*np,1),repelem(centers,np,1), ...
    zeros(n*np,1),repmat("unavailable",n*np,1),'VariableNames', ...
    {'window','pair','delay_sec','peak_r','time_sec','retained_fraction','status'});
if n == 0, return, end

fs = edf_input.Fs;
origin = (segment.edf_start_sample-1)/edf_input.trigger_Fs;
duration = (segment.edf_end_sample-segment.edf_start_sample)/edf_input.trigger_Fs;
[offset,hr] = hd_sample_map(segment,duration);
first = segment.eeg_start_sample;
data = eeg_input.EEG.data;
radius = wide_search_seconds();
span = radius+33; % 30 s half-window and 3 s filter padding on each side.
grid = (-radius*fs:(60+radius)*fs-1)/fs;
hb = wide_filter(hr);

% Same comparisons and overrides as the ordinary measurement pass.
mapping = get_hd_eeg_channel_mapping(overrides);
[~,rows] = ismember({'VEOGL','M2','Fp2'},mapping(:,1));
hd = unique_channels({eeg_input.EEG.chanlocs.labels},[mapping(rows,2).',{'Lm','Rm'}]);
edf = unique_channels({signal_headers.signal_labels},{'E1','M2','E2','ECG II','M1'});
hd_pairs = {[1 2],[1 3],[4 5],[4 5]};
edf_pairs = {[1 2],[1 3],4,[5 2]};
for p = 1:np
    h = hd(hd_pairs{p});
    e = edf(edf_pairs{p});
    if any(h==0) || h(1)==h(2) || any(h>size(data,1)) || ...
            any(e==0) || any(e>numel(signals))
        continue
    end
    meta = signal_headers(e);
    er = clinical_rate(meta,signals(e),header,edf_input);
    if ~isfinite(er), continue, end
    eb = wide_filter(er);
    lo = [meta.physical_min].';
    hi = [meta.physical_max].';
    step = (hi-lo)./([meta.digital_max].'-[meta.digital_min].');
    guard = (numel(eb)-1)/2;
    central = 1+3*er:er/fs:63*er;
    for w = 1:n
        row = (w-1)*np+p;
        t = centers(w);
        k0 = ceil(offset+(t-span)*hr);
        k1 = floor(offset+(t+span)*hr);
        idx = round((origin+t-33)*er)+(1:66*er);
        if ~isfinite(t) || t<span || t+span>duration || k0<0 || ...
                first+k1>min(segment.eeg_end_sample,size(data,2)) || ...
                idx(1)<1 || idx(end)>numel(signals{e(1)})
            peaks.status(row) = "edge";
            continue
        end
        if isfield(edf_input,'clinical_outages_sec') && ~isempty(edf_input.clinical_outages_sec) && ...
                any(origin+t+33>edf_input.clinical_outages_sec(:,1) & ...
                    origin+t-33<edf_input.clinical_outages_sec(:,2))
            peaks.status(row) = "outage";
            continue
        end
        raw = zeros(numel(e),numel(idx));
        for c = 1:numel(e)
            raw(c,:) = double(signals{e(c)}(idx));
        end
        % A clipped native sample can contaminate neighboring downsampled
        % values. Exclude the entire FIR support before taking every kth point.
        rail = any(raw<=lo+1.1*step | raw>=hi-1.1*step,1);
        clean = ~movmax(rail,[guard guard]);
        keep = clean(central);
        peaks.retained_fraction(row) = mean(keep);
        if mean(keep)<0.5 || any(~isfinite(raw),'all')
            peaks.status(row) = "bad signal";
            continue
        end
        x = double(data(h,first+(k0:k1)));
        if any(~isfinite(x),'all') || any(mean(diff(x,1,2)==0,2)>0.2) || ...
                any(mean(diff(raw(:,clean),1,2)==0,2)>0.2)
            peaks.status(row) = "bad signal";
            continue
        end
        x = conv(x(1,:)-x(2,:),hb,'same');
        position = offset+((t-30)+grid)*hr-k0;
        x = robust_scale(interp1(0:numel(x)-1,x,position,'linear'));
        y = raw(1,:);
        if numel(e)==2
            y = y-raw(2,:);
        end
        y = conv(y,eb,'same');
        y = robust_scale(y(central(keep)));
        if isempty(x) || isempty(y)
            peaks.status(row) = "flat difference";
            continue
        end
        r = sliding_pearson(x,y,keep);
        [~,i] = max(abs(r));
        peaks.delay_sec(row) = (i-1)/fs-radius;
        peaks.peak_r(row) = min(1,max(-1,r(i))); % FFT roundoff at perfect correlation
        peaks.status(row) = "measured";
    end
end
end

function indices = unique_channels(labels,requested)
indices = zeros(size(requested));
for i = 1:numel(requested)
    idx = find(strcmp(labels,requested{i}));
    if isscalar(idx), indices(i) = idx; end
end
end

function rate = clinical_rate(meta,signals,header,edf_input)
rate = NaN;
if ~all(isfield(meta,{'physical_min','physical_max','digital_min','digital_max', ...
        'samples_in_record','physical_dimension'}))
    return
end
for k = 1:numel(meta)
    h = meta(k);
    limits = [h.physical_min h.physical_max h.digital_min h.digital_max];
    r = h.samples_in_record/header.data_record_duration;
    if numel(limits)~=4 || ~all(isfinite(limits)) || ...
            h.physical_min>=h.physical_max || h.digital_min>=h.digital_max || ...
            ~strcmp(strtrim(h.physical_dimension),'uV') || ~isscalar(r) || ...
            ~isfinite(r) || r<edf_input.Fs || mod(r,edf_input.Fs)~=0 || ...
            (k>1 && r~=rate) || ...
            numel(signals{k})~=numel(edf_input.DC_trace)*r/edf_input.trigger_Fs
        rate = NaN;
        return
    end
    rate = r;
end
end

function b = wide_filter(rate)
radius = floor(rate/8);
taper = hamming(2*radius+1).';
b = fir1(2*radius,[4 30]/(rate/2),taper);
b = b-sum(b)*taper/sum(taper);
end

function x = robust_scale(x)
x = x-median(x);
x = min(max(x/max(median(abs(x)),1e-6),-6),6);
if ~all(isfinite(x)) || std(x)<1e-6
    x = [];
end
end

function r = sliding_pearson(x,y,keep)
% Keep EDF samples fixed at every lag. The HD mean and variance depend
% on which HD samples fall under the mask. Only full overlaps are used,
% so FFT wraparound in the first numel(keep)-1 samples is harmless.
y = y-mean(y);
fixed = zeros(size(keep));
fixed(keep) = y;
nfft = 2^nextpow2(numel(x));
valid = numel(keep):numel(x);
X = fft(x,nfft);
mask = fft(fliplr(double(keep)),nfft);
xy = ifft(X.*fft(fliplr(fixed),nfft),'symmetric');
sx = ifft(X.*mask,'symmetric');
sxx = ifft(fft(x.^2,nfft).*mask,'symmetric');
n = numel(y);
energy = sxx(valid)-sx(valid).^2/n;
% Avoid spuriously high correlations from nearly silent HD intervals.
r = xy(valid)./sqrt(max(energy,0.12*n)*sum(y.^2));
end
