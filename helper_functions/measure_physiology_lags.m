function windows = measure_physiology_lags(segment, eeg_input, edf_input, ...
    header, signal_headers, signals, overrides)
%MEASURE_PHYSIOLOGY_LAGS Estimate HD delay on the original clinical clock.
% Each measurement uses a 60 s window, with 3 s of same-segment padding
% on both sides for the filters. Positive delays mean HD appears late.
% This is a measurement pass only. No resampled signal enters the output EDF.

mapping = get_hd_eeg_channel_mapping(overrides);
[~, rows] = ismember({'VEOGL','M2','Fp2'}, mapping(:,1));
hd_labels = [mapping(rows,2).', {'Lm','Rm'}];
edf_labels = {'E1','M2','E2','ECG II'};
hd_idx = unique_indices({eeg_input.EEG.chanlocs.labels}, hd_labels);
edf_idx = unique_indices({signal_headers.signal_labels}, edf_labels);
duration = (segment.edf_end_sample - segment.edf_start_sample) / edf_input.trigger_Fs;
start_sec = (segment.edf_start_sample - 1) / edf_input.trigger_Fs;
hd_rate = (segment.eeg_end_sample - segment.eeg_start_sample) / duration;
fs = edf_input.Fs;
n = max(0, floor((duration - 6) / 60));
% Spread the spare seconds evenly before and after the measurement windows.
centers = round(((duration - n*60)/2 + (0:n-1)'*60 + 30)*fs) / fs;
pairs = ["EOG_M2","EOG_bipolar","ECG"];
hd_pairs = {[1 2], [1 3], [4 5]};
edf_pairs = {[1 2], [1 3], 4};
low = [4 4 5];
min_r = [0.20 0.20 0.15];
windows = table(repelem(centers,3,1), repmat(pairs(:),n,1), ...
    nan(n*3,1), nan(n*3,1), nan(n*3,1), nan(n*3,1), ...
    repmat("unavailable",n*3,1), 'VariableNames', ...
    {'time_sec','pair','delay_sec','peak_r','competitor','nearby_peak','status'});
if n == 0
    return
end

for p = 1:3
    h = hd_idx(hd_pairs{p});
    e = edf_idx(edf_pairs{p});
    if any(h == 0) || any(e == 0) || h(1)==h(2)
        continue
    end
    rates = [signal_headers(e).samples_in_record] / header.data_record_duration;
    rate = rates(1);
    expected = numel(edf_input.DC_trace) * rate / edf_input.trigger_Fs;
    if ~all(rates == rate) || rate < fs || mod(rate,fs) ~= 0 || ...
            ~all(strcmp(strtrim({signal_headers(e).physical_dimension}),'uV')) || ...
            any(cellfun(@numel,signals(e)) ~= expected)
        continue
    end
    [hsos,hgain] = band_filter(low(p),hd_rate);
    [esos,egain] = band_filter(low(p),rate);
    for w = 1:n
        row = 3*(w-1)+p;
        t = centers(w);
        % All indices below are zero-based until the actual array lookup.
        k0 = ceil((t-33)*hd_rate);
        k1 = floor((t+33)*hd_rate);
        hd = double(eeg_input.EEG.data(h,segment.eeg_start_sample+(k0:k1)));
        idx = round((start_sec+t-33)*rate) + (1:66*rate);
        clinical = zeros(numel(e),numel(idx));
        for c = 1:numel(e)
            clinical(c,:) = double(signals{e(c)}(idx));
        end
        if unusable(hd) || unusable(clinical) || ...
                clipped(clinical,signal_headers(e)) || ...
                (p < 3 && any(mean(abs(clinical) >= 1000,2) > 0.02))
            windows.status(row) = "bad signal";
            continue
        end
        x = filtfilt(hsos,hgain,hd(1,:)-hd(2,:));
        y = clinical(1,:);
        if numel(e) == 2
            y = y-clinical(2,:);
        end
        y = filtfilt(esos,egain,y);
        position = ((t-30) + (0:60*fs-1)/fs)*hd_rate - k0;
        x = interp1(0:numel(x)-1,x,position,'linear');
        y = y(1+3*rate : rate/fs : 63*rate);
        x = normalize_window(x);
        y = normalize_window(y);
        if isempty(x) || isempty(y)
            windows.status(row) = "flat difference";
            continue
        end
        [r, lags] = xcorr(x,y,2*fs,'coeff');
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
end

function indices = unique_indices(labels, requested)
indices = zeros(size(requested));
for i = 1:numel(requested)
    idx = find(strcmp(labels,requested{i}));
    if isscalar(idx)
        indices(i) = idx;
    end
end
end

function [sos,g] = band_filter(low,rate)
[z,p,k] = butter(4,[low 30]/(rate/2),'bandpass');
[sos,g] = zp2sos(z,p,k);
end

function bad = unusable(x)
% Large DC bias on HD electrodes alone does not indicate clipping.
bad = any(~isfinite(x),'all') || any(mean(diff(x,1,2)==0,2) > 0.2);
end

function bad = clipped(x,headers)
lo = [headers.physical_min].';
hi = [headers.physical_max].';
step = (hi-lo) ./ ([headers.digital_max].'-[headers.digital_min].');
bad = any(x <= lo+1.1*step | x >= hi-1.1*step,'all');
end

function x = normalize_window(x)
limit = 6*median(abs(x));
x = min(max(x,-limit),limit);
x = x-mean(x);
if ~all(isfinite(x)) || std(x) < 1e-6
    x = [];
end
end
