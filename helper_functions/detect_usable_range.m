function [usable_sec, evidence] = detect_usable_range(segments, eeg_input, channel_mapping)
%DETECT_USABLE_RANGE Find a persistent terminal failure in mapped HD signals.
% Each row is [start end] on that segment's clinical clock, in seconds.
% Earlier segments always retain their full bounds. Only shorten the last
% segment if widespread failure continues to the end of the SET, including
% any data beyond the last trigger. Never select a range by timing fit.

usable_sec = [zeros(height(segments),1), segments.edf_duration_sec];
evidence = [];
segment = segments(end,:);
fs = eeg_input.Fs;
first = segment.eeg_start_sample;
data = eeg_input.EEG.data;
min_failure_sec = 600;
guard_sec = 60;    % zero-phase high-pass can spread artifacts backwards
sd_limits = [1 100];   % uV, per second, before any alignment filters
min_channels = 9;
if segment.eeg_duration_sec < min_failure_sec
    return
end

% Overrides can reuse a physical channel. Count it only once.
labels = unique(channel_mapping(:,2),'stable');
hd_labels = {eeg_input.EEG.chanlocs.labels};
if numel(labels) < min_channels || any(cellfun(@(label) nnz(strcmp(hd_labels,label)) ~= 1,labels))
    % Preserve the original per-channel diagnostics in report mode.
    % Step 5 still requires the mapped sources for export.
    fprintf('AUTO cannot screen the mapped HD sources unambiguously. Keeping full checks.\n')
    return
end
[~,rows] = ismember(labels,hd_labels);
% A normal final second rules out a terminal failure. This window also
% covers the fractional second left over from complete one-second blocks.
last_sd = std(double(data(rows,end-fs+1:end)),0,2);
if nnz(last_sd < sd_limits(1) | last_sd > sd_limits(2)) < min_channels
    return
end

n = floor((size(data,2)-first+1)/fs);
sd = zeros(numel(rows),n);
% Bound the temporary copy even on long nights with a 128-channel SET.
for k = 1:300:n
    seconds = k:min(k+299,n);
    start = first+(k-1)*fs;
    samples = double(data(rows,start:start+numel(seconds)*fs-1));
    sd(:,seconds) = reshape(std(reshape(samples,numel(rows),fs,[]),0,2),numel(rows),[]);
end
bad_count = sum(sd < sd_limits(1) | sd > sd_limits(2),1);
% The last recovered second ends every earlier dropout.
onset = find([true bad_count < min_channels],1,'last') - 1;
if segment.eeg_duration_sec-onset < min_failure_sec
    return
end
[offset, rate] = hd_sample_map(segment,segment.edf_duration_sec);
onset_sec = (onset*fs-offset)/rate;
cutoff = 60*floor((onset_sec-guard_sec)/60);
% ECG from Lm-Rm can survive failure of all mapped output sources.
% Missing timing evidence alone is allowed. A segment with no usable
% mapped HD data is unsafe even when the common clock is well supported.
assert(cutoff > 0 && any(bad_count(1:floor((cutoff*rate+offset)/fs)) < min_channels), ...
    'detect_usable_range:NoUsableData', ...
    'Terminal HD failure leaves no usable data in the final segment. Review the recording.')
usable_sec(end,2) = cutoff;
evidence = struct('labels',{labels},'sd',sd,'sd_limits',sd_limits, ...
    'min_channels',min_channels,'bad_count',bad_count, ...
    'time_sec',((0:n-1)*fs-offset)/rate,'onset_sec',onset_sec, ...
    'cutoff_sec',cutoff,'duration_sec',segment.edf_duration_sec);
end
