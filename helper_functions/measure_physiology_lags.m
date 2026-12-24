function [windows, channel_quality] = measure_physiology_lags(segment, eeg_input, edf_input, ...
    header, signal_headers, signals, overrides, resampled, usable_sec, window_sec)
%MEASURE_PHYSIOLOGY_LAGS Estimate HD delay on the original clinical clock.
% Each measurement has 3 s of same-segment filter padding on both sides.
% Use disjoint 30 s windows for short segments and 60 s otherwise.
% Positive delays mean HD appears late.
% This is a measurement pass only. No resampled signal enters the output EDF.
% For delivery checks, RESAMPLED supplies the actual Step 6 data, labels
% and valid_range. The raw EEG and overrides are then unused.
% CHANNEL_QUALITY gives one status per input, pair and window before
% differencing. An "ok" input can still belong to a rejected comparison.
% USABLE_SEC restricts both passes to complete padded windows. Keep the
% original trigger clock and window centers for a shortened interval.
% A local drift probe may request 10 or 20 s windows. These supplement
% the normal grid, never adding weight to recording-wide regression.

edf_labels = {'E1','M2','E2','ECG II'};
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
    hd_pairs = {[1 2], [1 3], [4 5]};
    data = eeg_input.EEG.data;
    first = segment.eeg_start_sample;
    [source_offset, hd_rate] = hd_sample_map(segment,duration);
    bounds = [first segment.eeg_end_sample];
else
    labels = {'VEOGL','M2','Fp2','Lm-Rm'};
    [hd_idx, hd_status] = unique_indices(resampled.labels,labels);
    hd_pairs = {[1 2], [1 3], 4};
    data = resampled.data;
    first = 1;
    source_offset = 0;  % The delivered samples are already on the EDF grid.
    hd_rate = fs;
    % Leave the high-pass filter transients and zero-filled edges out.
    bounds = resampled.valid_range + [60 -60]*fs;
end
if nargin < 10
    window_sec = physiology_window_seconds(segment);
else
    assert(isscalar(window_sec) && ismember(window_sec,[10 20]), ...
        'measure_physiology_lags:InvalidProbe','Expected a 10 or 20 s local window.')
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
pairs = ["EOG_M2","EOG_bipolar","ECG"];
edf_pairs = {[1 2], [1 3], 4};
low = [4 4 5];
min_r = [0.20 0.20 0.15];
windows = table(repelem(centers,3,1), repmat(pairs(:),n,1), ...
    nan(n*3,1), nan(n*3,1), nan(n*3,1), nan(n*3,1), ...
    repmat("unavailable",n*3,1), 'VariableNames', ...
    {'time_sec','pair','delay_sec','peak_r','competitor','nearby_peak','status'});
rates = nan(size(edf_idx));
for c = find(edf_idx ~= 0)
    k = edf_idx(c);
    rates(c) = signal_headers(k).samples_in_record / header.data_record_duration;
    expected = numel(edf_input.DC_trace) * rates(c) / edf_input.trigger_Fs;
    if ~isfinite(rates(c)) || rates(c) < fs || mod(rates(c),fs) ~= 0
        edf_status(c) = "invalid rate";
    elseif ~strcmp(strtrim(signal_headers(k).physical_dimension),'uV')
        edf_status(c) = "invalid units";
    elseif k > numel(signals) || numel(signals{k}) ~= expected
        edf_status(c) = "length mismatch";
    end
end

quality = cell(3,1);
for p = 1:3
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
    [hsos,hgain] = band_filter(low(p),hd_rate);
    [esos,egain] = band_filter(low(p),rate);
    for w = 1:n
        row = 3*(w-1)+p;
        inputs = (w-1)*count + (1:count);
        t = centers(w);
        % All indices below are zero-based until the actual array lookup.
        k0 = ceil(source_offset + (t-padded_half)*hd_rate);
        k1 = floor(source_offset + (t+padded_half)*hd_rate);
        if first+k0 < bounds(1) || first+k1 > bounds(2)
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
        status = [signal_status(hd); signal_status(clinical,signal_headers(e),p < 3)];
        if any(status ~= "ok")
            quality{p}.status(inputs) = status;
            windows.status(row) = "bad signal";
            continue
        end
        x = hd(1,:);
        if numel(h) == 2
            x = x-hd(2,:);
        end
        x = filtfilt(hsos,hgain,x);
        y = clinical(1,:);
        if numel(e) == 2
            y = y-clinical(2,:);
        end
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

function status = signal_status(x,headers,check_voltage)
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
    status(any(x <= lo+1.1*step | x >= hi-1.1*step,2)) = "clipped";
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
