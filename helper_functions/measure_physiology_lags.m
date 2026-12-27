function [windows, channel_quality, stats] = measure_physiology_lags(segment, eeg_input, edf_input, ...
    header, signal_headers, signals, overrides, resampled, usable_sec, window_sec, pool)
%MEASURE_PHYSIOLOGY_LAGS Estimate HD delay on the original clinical clock.
% Each measurement has 3 s of same-segment filter padding on both sides.
% Use disjoint 30 s windows for short segments and 60 s otherwise.
% Positive delays mean HD appears late.
% This is a measurement pass only. No resampled signal enters the output EDF.
% For delivery checks, RESAMPLED supplies the actual Step 6 data, labels
% and valid_range. The raw EEG and overrides are then unused.
% CHANNEL_QUALITY gives one status per input, pair and window before
% differencing. An "ok" input can still belong to a rejected comparison.
% MASKED marks attempts to recover a bipolar EDF difference after a raw
% voltage or clipping warning. RETAINED_FRACTION is the share of central
% EDF samples available across all lags (zero for unmeasured windows).
% USABLE_SEC restricts both passes to complete padded windows. Keep the
% original trigger clock and window centers for a shortened interval.
% A local drift probe may request 10 or 20 s windows. These supplement
% the normal grid, never adding weight to recording-wide regression.
% For corroboration, set WINDOW_SEC=[] and list candidates in POOL.pairs.
% On raw HD data POOL.timing is the complete frozen segment correction.
% STATS holds additive Pearson sums at all ordinary lags (n=0 if unusable).
% No individual peak selection is applied before pooling.
% POOL.position_fragments reserves short masked scalp measurements for
% measure_ecg_position_bias. Their sample counts go in fragment_n only.

pooling = nargin >= 11;
extended = pooling && isfield(pool,'extended') && pool.extended;
fragments = pooling && isfield(pool,'position_fragments') && pool.position_fragments;
if fragments
    assert(isempty(resampled) && isempty(window_sec) && ~extended && ...
        all(ismember(pool.pairs(:),["Mastoid","EOG_M2","EOG_bipolar"])), ...
        'measure_physiology_lags:InvalidFragmentPass', ...
        'Position calibration requires original scalp waveforms on the regular grid.')
end
stats = [];
knots = [];
edf_labels = {'E1','M2','E2','ECG II','M1'};
[edf_idx, edf_status] = unique_indices({signal_headers.signal_labels}, edf_labels);
duration = (segment.edf_end_sample - segment.edf_start_sample) / edf_input.trigger_Fs;
start_sec = (segment.edf_start_sample - 1) / edf_input.trigger_Fs;
fs = edf_input.Fs;
search_samples = round(physiology_search_seconds()*fs);
if nargin < 8 || isempty(resampled)
    mapping = get_hd_eeg_channel_mapping(overrides);
    [~, rows] = ismember({'VEOGL','M2','Fp2'}, mapping(:,1));
    labels = [mapping(rows,2).', {'Lm','Rm'}];
    [hd_idx, hd_status] = unique_indices({eeg_input.EEG.chanlocs.labels}, labels);
    hd_pairs = {[1 2], [1 3], [4 5], [4 5]};
    data = eeg_input.EEG.data;
    first = segment.eeg_start_sample;
    if pooling
        [source_offset, hd_rate, knots, gaps] = hd_sample_map(segment,duration,pool.timing);
    else
        [source_offset, hd_rate] = hd_sample_map(segment,duration);
    end
    bounds = [first segment.eeg_end_sample];
else
    labels = {'VEOGL','M2','Fp2','Lm-Rm'};
    [hd_idx, hd_status] = unique_indices(resampled.labels,labels);
    hd_pairs = {[1 2], [1 3], 4, 4};
    data = resampled.data;
    first = 1;
    source_offset = 0;  % The delivered samples are already on the EDF grid.
    hd_rate = fs;
    % Leave the high-pass filter transients and zero-filled edges out.
    bounds = resampled.valid_range + [60 -60]*fs;
end
if nargin < 10 || (pooling && isempty(window_sec))
    window_sec = physiology_window_seconds(segment);
else
    assert(isscalar(window_sec) && ismember(window_sec,[10 20]), ...
        'measure_physiology_lags:InvalidProbe','Expected a 10 or 20 s local window.')
end
% Only the original 60 s grid permits shorter contributions to a pool.
% A fragment never supplies an individual delay or corroborates a clock.
minimum = .5;
if window_sec==60
    if extended, minimum = 15/60; end
    if fragments, minimum = 3/60; end
end
half = window_sec/2;
padded_half = half + 3;
n = max(0, floor((duration - 6) / window_sec));
% Spread the spare seconds evenly before and after the measurement windows.
centers = round(((duration - n*window_sec)/2 + (0:n-1)'*window_sec + half)*fs) / fs;
if nargin >= 9
    centers = centers(centers-padded_half >= usable_sec(1) & centers+padded_half <= usable_sec(2));
end
% The original and delivered passes use the same fixed grid. Exclude any
% window whose signal or filter padding touches a known clinical outage.
if isfield(edf_input,'clinical_outages_sec')
    for gap = edf_input.clinical_outages_sec'
        centers = centers(start_sec+centers+padded_half<=gap(1) | ...
            start_sec+centers-padded_half>=gap(2));
    end
end
n = numel(centers);
% Coarse restart advances change only where we read the original HD
% samples. All peak tests and the subsequent fit use the ordinary radius.
offsets = repmat(source_offset,n,1);
if ~pooling && (nargin<8 || isempty(resampled)) && isfield(edf_input,'wide_outage_sec')
    post = start_sec+centers>=edf_input.wide_outage_sec(2);
    offsets(post) = source_offset+hd_rate*edf_input.coarse_sec;
end
pairs = physiology_pairs();
edf_pairs = {[1 2], [1 3], 4, [5 2]};
low = [4 4 5 4];
min_r = [0.20 0.20 0.15 0.20];
if pooling
    [known,idx] = ismember(pool.pairs(:).',pairs);
    assert(all(known) && numel(unique(idx))==numel(idx), ...
        'measure_physiology_lags:InvalidPairs','Expected distinct physiological pairs.')
    pairs = pairs(idx);
    hd_pairs = hd_pairs(idx);
    edf_pairs = edf_pairs(idx);
    low = low(idx);
    interior = true(n,1);
    if isempty(resampled)
        interior = pool_interior(centers,padded_half,duration,start_sec,edf_input, ...
            source_offset,hd_rate,knots,gaps,diff(bounds));
    end
end
np = numel(pairs);
windows = table(repelem(centers,np,1), repmat(pairs(:),n,1), ...
    nan(n*np,1), nan(n*np,1), nan(n*np,1), nan(n*np,1), ...
    repmat("unavailable",n*np,1),false(n*np,1),zeros(n*np,1), 'VariableNames', ...
    {'time_sec','pair','delay_sec','peak_r','competitor','nearby_peak','status', ...
    'masked','retained_fraction'});
if pooling
    count = zeros(n*np,1);
    sums = zeros(n*np,2*search_samples+1);
    stats = table(windows.time_sec,windows.pair,count,sums,sums,sums,count,count, ...
        'VariableNames',{'time_sec','pair','n','sx','sxx','sxy','sy','syy'});
    if fragments, stats.fragment_n = count; end
elseif isfield(edf_input,'wide_outage_sec')
    windows.coarse_sec = edf_input.coarse_sec*(start_sec+windows.time_sec>=edf_input.wide_outage_sec(2));
end
rates = nan(size(edf_idx));
for c = find(edf_idx ~= 0)
    k = edf_idx(c);
    rates(c) = signal_headers(k).samples_in_record / header.data_record_duration;
    expected = numel(edf_input.DC_trace) * rates(c) / edf_input.trigger_Fs;
    if ~isfinite(rates(c)) || rates(c) < fs || mod(rates(c),fs) ~= 0
        edf_status(c) = "invalid rate";
    elseif ~strcmp(strtrim(signal_headers(k).physical_dimension),'uV')
        edf_status(c) = "invalid units";
    elseif ~valid_range(signal_headers(k))
        edf_status(c) = "invalid range";
    elseif k > numel(signals) || numel(signals{k}) ~= expected
        edf_status(c) = "length mismatch";
    end
end

quality = cell(np,1);
for p = 1:np
    h = hd_idx(hd_pairs{p});
    e = edf_idx(edf_pairs{p});
    hs = hd_status(hd_pairs{p});
    es = edf_status(edf_pairs{p});
    if numel(h) == 2 && h(1) ~= 0 && h(1) == h(2)
        hs(:) = "same source";
    end
    rate = rates(edf_pairs{p}(1));
    if all(es == "ok") && any(rates(edf_pairs{p}) ~= rate)
        es(:) = "rate mismatch";
    end
    status = [hs es].';
    available = all(status == "ok");
    if ~available
        status(status == "ok") = "not checked";
    end
    channels = string([labels(hd_pairs{p}), edf_labels(edf_pairs{p})]).';
    systems = [repmat("HD",numel(h),1); repmat("EDF",numel(e),1)];
    count = numel(channels);
    quality{p} = table(repelem(centers,count,1), repmat(pairs(p),n*count,1), ...
        repmat(systems,n,1), repmat(channels,n,1), repmat(status,n,1), ...
        'VariableNames',{'time_sec','pair','system','channel','status'});
    if n == 0 || ~available
        continue
    end
    if ~pooling
        [hsos,hgain] = band_filter(low(p),hd_rate);
        [esos,egain] = band_filter(low(p),rate);
    end
    hd_fir = [];
    for w = 1:n
        row = np*(w-1)+p;
        inputs = (w-1)*count + (1:count);
        t = centers(w);
        source_offset = offsets(w);
        % All indices below are zero-based until the actual array lookup.
        if isempty(knots)
            k0 = ceil(source_offset + (t-padded_half)*hd_rate);
            k1 = floor(source_offset + (t+padded_half)*hd_rate);
        else
            span = interp1(knots(:,1),knots(:,2),t+[-padded_half padded_half]);
            k0 = ceil(span(1));
            k1 = floor(span(2));
        end
        if (pooling && ~interior(w)) || first+k0 < bounds(1) || first+k1 > bounds(2)
            windows.status(row) = "edge";
            quality{p}.status(inputs) = "edge";
            continue
        end
        hd = double(data(h,first+(k0:k1)));
        idx = round((start_sec+t-padded_half)*rate) + (1:(window_sec+6)*rate);
        clinical = zeros(numel(e),numel(idx));
        for c = 1:numel(e)
            clinical(c,:) = double(signals{e(c)}(idx));
        end
        % Screen every input even when a different one has already failed.
        [edf_quality,rail] = signal_status(clinical,signal_headers(e),numel(e)==2);
        status = [signal_status(hd); edf_quality];
        recover = any(status ~= "ok");
        if recover
            quality{p}.status(inputs) = status;
            if numel(e)~=2 || ~all(ismember(status,["ok","clipped","high voltage"]))
                windows.status(row) = "bad signal";
                continue
            end
        end
        x = hd(1,:);
        if numel(h) == 2
            x = x-hd(2,:);
        end
        y = clinical(1,:);
        if numel(e) == 2
            y = y-clinical(2,:);
        end
        if recover || pooling
            if isempty(hd_fir)
                hd_fir = recovery_filter(low(p),hd_rate);
                edf_fir = recovery_filter(low(p),rate);
            end
            windows.masked(row) = recover;
            grid = (t-half) + (-search_samples:window_sec*fs-1+search_samples)/fs;
            if isempty(knots)
                position = source_offset + grid*hd_rate - k0;
            else
                position = interp1(knots(:,1),knots(:,2),grid) - k0;
            end
            [r,lags,retained,reason,moments] = masked_lags(x,y,rail,hd_fir,edf_fir, ...
                position,rate,fs,search_samples,recover,pooling,minimum);
            windows.retained_fraction(row) = retained;
            if reason ~= "ok"
                windows.status(row) = reason;
                continue
            end
            if pooling
                if fragments && retained<.5
                    stats.fragment_n(row) = moments.n;
                    windows.status(row) = "fragment";
                else
                    stats.n(row) = moments.n;
                    windows.status(row) = "pooled";
                end
                stats.sx(row,:) = moments.sx;
                stats.sxx(row,:) = moments.sxx;
                stats.sxy(row,:) = moments.sxy;
                stats.sy(row) = moments.sy;
                stats.syy(row) = moments.syy;
                continue
            end
        else
            windows.retained_fraction(row) = 1;
            x = filtfilt(hsos,hgain,x);
            y = filtfilt(esos,egain,y);
            position = source_offset + ((t-half) + (0:window_sec*fs-1)/fs)*hd_rate - k0;
            x = interp1(0:numel(x)-1,x,position,'linear');
            y = y(1+3*rate : rate/fs : (window_sec+3)*rate);
            x = normalize_window(x);
            y = normalize_window(y);
            if isempty(x) || isempty(y)
                windows.status(row) = "flat difference";
                continue
            end
            [r, lags] = xcorr(x,y,search_samples,'coeff');
        end
        mag = abs(r);
        [peak,i] = max(mag);
        distance = abs(lags-lags(i))/fs;
        other = max(mag(distance > 0.15));
        % A QRS complex can have strong opposite-polarity lobes only
        % 20-30 ms apart. Look for distinct local maxima within the
        % main peak's neighborhood, excluding its own shoulders.
        local = find(mag(2:end-1) >= mag(1:end-2) & ...
            mag(2:end-1) > mag(3:end))+1;
        nearby = local(distance(local) > 0.015 & distance(local) <= 0.15);
        second = max([0; reshape(mag(nearby),[],1)]);
        windows.peak_r(row) = r(i);
        windows.competitor(row) = other;
        windows.nearby_peak(row) = second;
        if i == 1 || i == numel(mag)
            windows.status(row) = "search limit";
            continue
        end
        fraction = (mag(i+1)-mag(i-1)) / ...
            (2*max(eps,2*peak-mag(i-1)-mag(i+1)));
        windows.delay_sec(row) = (lags(i)+fraction)/fs;
        if peak < min_r(p)
            windows.status(row) = "weak";
        elseif peak < 1.5*other
            windows.status(row) = "ambiguous";
        elseif second >= 0.90*peak
            windows.status(row) = "nearby ambiguity";
        else
            windows.status(row) = "accepted";
        end
    end
end
channel_quality = vertcat(quality{:});
end

function interior = pool_interior(t,pad,duration,start_sec,edf,offset,rate,knots,gaps,span)
% Require the same 60 s margin from supported output edges as at delivery.
% Clinical gaps inside a segment only exclude windows touching the gap.
limits = [0 duration];
if isfield(edf,'wide_outage_sec') && ~isempty(edf.wide_outage_sec)
    edge = ceil(edf.wide_outage_sec*edf.Fs)-round(start_sec*edf.Fs);
    if edge(1)<=0
        limits(1) = max(0,edge(2)/edf.Fs);
    elseif edge(2)>round(duration*edf.Fs)
        limits(2) = min(duration,(edge(1)-1)/edf.Fs);
    end
end
left = t-pad-60;
right = t+pad+60;
interior = left>=limits(1) & right<=limits(2);
if isempty(knots)
    interior = interior & offset+left*rate>=0 & offset+right*rate<=span;
else
    interior = interior & interp1(knots(:,1),knots(:,2),left)>=0 & ...
        interp1(knots(:,1),knots(:,2),right)<=span;
    for gap = gaps'
        interior = interior & (t+pad<=gap(1) | t-pad>=gap(2));
    end
end
end

function [indices, status] = unique_indices(labels, requested)
indices = zeros(size(requested));
status = repmat("ok",size(requested));
for i = 1:numel(requested)
    idx = find(strcmp(labels,requested{i}));
    if isempty(idx)
        status(i) = "missing";
    elseif ~isscalar(idx)
        status(i) = "duplicate";
    else
        indices(i) = idx;
    end
end
end

function [sos,g] = band_filter(low,rate)
[z,p,k] = butter(4,[low 30]/(rate/2),'bandpass');
[sos,g] = zp2sos(z,p,k);
end

function b = recovery_filter(low,rate)
% Centered FIR with at most 125 ms support on either side. Remove residual
% DC gain from the short windowed bandpass so common offsets cannot leak.
radius = floor(rate/8);
taper = hamming(2*radius+1).';
b = fir1(2*radius,[low 30]/(rate/2),taper);
b = b - sum(b)*taper/sum(taper);
end

function [r,lags,fraction,reason,moments] = masked_lags(x,y,rail,hb,eb,position,rate,fs,radius,recover,pooling,minimum)
% Keep the same EDF samples for every hypothesis. HD has an extra search
% radius of context on each side, inside the existing 3 s of padding.
r = [];
lags = [];
moments = [];
reason = "bad signal";
guard = (numel(eb)-1)/2;
clean = ~movmax(any(rail,1),[guard guard]);
central = 1+3*rate:numel(y)-3*rate;
native = clean(central);
keep = native(1:rate/fs:end);
fraction = mean(keep);
if ~recover, minimum = .5; end
if fraction < minimum || (recover && mean(abs(y(central(native))) >= 1000) > 0.02)
    return
end

% Filter the difference on its original clock. The support mask excludes
% every output influenced by either rail, including skipped native phases.
x = conv(x,hb,'same');
y = conv(y,eb,'same');
x = normalize_window(interp1(0:numel(x)-1,x,position,'linear'));
y = y(central(1:rate/fs:end));
y = normalize_window(y(keep));
reason = "flat difference";
if isempty(x) || isempty(y)
    return
end

% Compute Pearson r on the retained samples at each lag. Leave holes in
% their original positions. Only the HD mean and energy vary with lag.
mask = [zeros(1,radius) double(keep) zeros(1,radius)];
fixed = zeros(size(mask));
fixed(mask==1) = y;
sx = xcorr(x,mask,radius);
sxx = xcorr(x.^2,mask,radius);
energy = sxx - sx.^2/numel(y);
if any(energy < (numel(y)-1)*1e-12)
    return
end
[xy,lags] = xcorr(x,fixed,radius);
if pooling
    moments = struct('n',numel(y),'sx',sx,'sxx',sxx,'sxy',xy, ...
        'sy',sum(y),'syy',sum(y.^2));
else
    r = xy./sqrt(energy*sum(y.^2));
end
reason = "ok";
end

function valid = valid_range(h)
valid = all(isfield(h,{'physical_min','physical_max','digital_min','digital_max'}));
if ~valid, return, end
limits = [h.physical_min h.physical_max h.digital_min h.digital_max];
valid = numel(limits)==4 && all(isfinite(limits)) && ...
    h.physical_min < h.physical_max && h.digital_min < h.digital_max;
end

function [status,rail] = signal_status(x,headers,check_voltage)
% Large DC bias on HD electrodes alone does not indicate clipping.
% Report the most specific failure for each channel separately.
status = repmat("ok",size(x,1),1);
if nargin > 1
    if check_voltage
        status(mean(abs(x) >= 1000,2) > 0.02) = "high voltage";
    end
    lo = [headers.physical_min].';
    hi = [headers.physical_max].';
    step = (hi-lo) ./ ([headers.digital_max].'-[headers.digital_min].');
    rail = x <= lo+1.1*step | x >= hi-1.1*step;
    status(any(rail,2)) = "clipped";
end
status(mean(diff(x,1,2)==0,2) > 0.2) = "flat";
status(any(~isfinite(x),2)) = "nonfinite";
end

function x = normalize_window(x)
limit = 6*median(abs(x));
x = min(max(x,-limit),limit);
x = x-mean(x);
if ~all(isfinite(x)) || std(x) < 1e-6
    x = [];
end
end
