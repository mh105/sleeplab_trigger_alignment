function [resampled_eeg_segment_data, sanity_figure_handles, valid_ranges] = ...
    resample_eeg_segments( ...
    eeg_segment_data, matched_segments, edf_input, ...
    aligned_eeg_channel_names, plot_sanity_check, timing)
%RESAMPLE_EEG_SEGMENTS Resample HD-EEG segments onto the EDF scalp clock.
%   The EDF time axis is the reference. Each segment uses the inverse
%   of its fitted trigger clock, optionally refined by physiological
%   timing. Each channel is converted to double, mean-centered,
%   and zero-phase high-pass filtered with an 80-dB stopband at 0.15 Hz
%   and a 0.30-Hz passband edge. A low-pass-scaled Kaiser-windowed sinc
%   resampler then applies the 120-Hz passband / 128-Hz stopband
%   antialiasing response while evaluating the signal directly on the
%   exact EDF scalp sample grid.
%   RESAMPLE_EEG_SEGMENTS(..., ALIGNED_EEG_CHANNEL_NAMES,
%   PLOT_SANITY_CHECK) creates a 5-by-2 trace
%   comparison using the middle 30 seconds of the first 10 minutes, plus a
%   Welch-spectrum figure for each matched segment. These plots include
%   the eight scalp and two HD-EEG mastoid sources, not auxiliary VEOGL
%   data. The optional second output contains trace and spectrum figure-handle
%   vectors indexed by segment.
%   Optional TIMING has one struct per segment. At clinical EDF time t
%   in seconds since the segment start, sample the trigger-aligned HD
%   signal at t + physiology_delay(timing, t). Optional ZONES contain
%   [start_sec end_sec delta_sec] on that local clock. A positive delay
%   advances HD. Without TIMING the trigger mapping is unchanged.
%   VALID_RANGES gives the one-based inclusive local scalp sample bounds
%   [first last] for each segment. Columns outside these bounds remain
%   zero and must be excluded from the matched mask in Step 7. The same
%   applies to any clinical restart interval [start,end) within a segment.
%   Optional EDF_INPUT.wide_outage_sec is one [start,end) in absolute
%   EDF seconds. A crossing outage trims support at the segment edges.
%   When these occur, both QA plots use the longest uninterrupted span.

if nargin < 5
    plot_sanity_check = false;
end

edf_Fs = edf_input.Fs;
edf_trigger_Fs = edf_input.trigger_Fs;
aligned_eeg_channel_names = string(aligned_eeg_channel_names);

assert(exist('buttord', 'file') == 2 && ...
    exist('butter', 'file') == 2 && ...
    exist('zp2sos', 'file') == 2 && ...
    exist('filtfilt', 'file') == 2 && ...
    exist('kaiserord', 'file') == 2 && ...
    exist('kaiser', 'file') == 2, ...
    'resample_eeg_segments:MissingSignalProcessingToolbox', ...
    ['The Signal Processing Toolbox must be on the MATLAB path before ' ...
    'resampling.'])

n_segments = height(matched_segments);
if nargin < 6
    timing = repmat(struct('offset_sec', 0, 'drift_sec_per_sec', 0), ...
        n_segments, 1);
end
assert(isstruct(timing) && numel(timing) == n_segments && ...
    all(isfield(timing, {'offset_sec', 'drift_sec_per_sec'})), ...
    'resample_eeg_segments:InvalidTiming', ...
    'Provide one offset and drift estimate per matched segment.')
valid_ranges = zeros(n_segments, 2);
n_channels = numel(aligned_eeg_channel_names);
sanity_figure_handles.trace = gobjects(0, 1);
sanity_figure_handles.spectrum = gobjects(0, 1);
if plot_sanity_check
    sanity_figure_handles.trace = gobjects(n_segments, 1);
    sanity_figure_handles.spectrum = gobjects(n_segments, 1);
end
assert(numel(eeg_segment_data) == n_segments, ...
    'resample_eeg_segments:SegmentCountMismatch', ...
    'The EEG cell array must contain one entry per matched segment.')

scalp_samples_per_trigger_sample = edf_Fs / edf_trigger_Fs;
ratio_tolerance = 10 * eps(max(abs( ...
    scalp_samples_per_trigger_sample), 1));
assert(abs(scalp_samples_per_trigger_sample - ...
    round(scalp_samples_per_trigger_sample)) <= ratio_tolerance, ...
    'resample_eeg_segments:NonintegerEdfRateRatio', ...
    ['The EDF scalp sampling rate must be an integer multiple of the ' ...
    'EDF trigger sampling rate.'])

resampled_eeg_segment_data = cell(n_segments, 1);
wide_outage = [];
if isfield(edf_input,'wide_outage_sec') && ~isempty(edf_input.wide_outage_sec)
    interval = edf_input.wide_outage_sec;
    assert(isnumeric(interval) && isreal(interval) && isequal(size(interval),[1 2]) && ...
        all(isfinite(interval)) && interval(1)>=0 && interval(2)>interval(1), ...
        'resample_eeg_segments:InvalidOutage', ...
        'Expected a single increasing pair of absolute EDF outage times.')
    wide_outage = ceil(double(interval)*edf_Fs);
end

for segment_i = 1:n_segments
    assert(size(eeg_segment_data{segment_i}, 1) == ...
        n_channels, ...
        'resample_eeg_segments:ChannelCountMismatch', ...
        ['EEG segment %d must contain one row per aligned EEG channel ' ...
        'name.'], segment_i)

    eeg_sample_span = double( ...
        matched_segments.eeg_end_sample(segment_i) - ...
        matched_segments.eeg_start_sample(segment_i));
    assert(size(eeg_segment_data{segment_i}, 2) == eeg_sample_span + 1, ...
        'resample_eeg_segments:UnexpectedEegSegmentLength', ...
        'EEG segment %d does not match its reported sample bounds.', ...
        segment_i)

    edf_trigger_sample_span = double( ...
        matched_segments.edf_end_sample(segment_i) - ...
        matched_segments.edf_start_sample(segment_i));
    edf_duration_sec = edf_trigger_sample_span / edf_trigger_Fs;

    target_sample_span = edf_trigger_sample_span * ...
        scalp_samples_per_trigger_sample;
    target_span_tolerance = 10 * eps(max(abs(target_sample_span), 1));
    assert(abs(target_sample_span - round(target_sample_span)) <= ...
        target_span_tolerance, ...
        'resample_eeg_segments:NonintegerTargetSampleSpan', ...
        'EDF segment %d does not map to an integer scalp sample span.', ...
        segment_i)
    expected_sample_count = round(target_sample_span) + 1;

    % Determine support only after composing both fits. The fitted clock
    % need not cross either endpoint, even without physiology enabled.
    [source_offset, effective_hd_eeg_Fs, knots, gaps] = hd_sample_map( ...
        matched_segments(segment_i,:), edf_duration_sec, timing(segment_i));
    fprintf(['  Segment %d HD lookup from first matched sample: ' ...
        '%+.6f samples at EDF segment start, '],segment_i,source_offset)
    if ~isempty(knots)
        effective_hd_eeg_Fs = diff(knots(:,2)) ./ diff(knots(:,1));
        % The unobserved interval between two offset estimates says
        % nothing about sampling rate. Never use it for filter design.
        effective_hd_eeg_Fs(ismember(knots(1:end-1,1),gaps(:,1))) = [];
        fprintf('%.9f to %.9f samples per EDF second.\n', ...
            min(effective_hd_eeg_Fs),max(effective_hd_eeg_Fs))
    else
        fprintf('%.9f samples per EDF second.\n',effective_hd_eeg_Fs)
    end
    valid_range = supported_range(source_offset, effective_hd_eeg_Fs, ...
        eeg_sample_span, edf_Fs, expected_sample_count, segment_i, knots);
    % Zero-based, half-open EDF sample intervals. Round both limits up
    % so the first recovered sample uses the new offset immediately.
    gap_samples = ceil(gaps * edf_Fs);
    if valid_range(1) > 1 || valid_range(2) < expected_sample_count
        fprintf(['  Segment %d: masking %d leading and %d trailing ' ...
            'scalp samples outside HD support.\n'],segment_i, ...
            valid_range(1)-1,expected_sample_count-valid_range(2))
    end
    if ~isempty(wide_outage)
        % A shared outage may extend beyond both sides of the trigger
        % gap. Leave strictly internal restarts to the piecewise map.
        edge = wide_outage - round((double(matched_segments.edf_start_sample(segment_i))-1) ...
            * scalp_samples_per_trigger_sample);
        supported = valid_range;
        if edge(1)<=0
            valid_range(1) = max(valid_range(1),edge(2)+1);
        elseif edge(2)>=expected_sample_count
            valid_range(2) = min(valid_range(2),edge(1));
        end
        assert(valid_range(2)>valid_range(1),'resample_eeg_segments:InsufficientOverlap', ...
            'Segment %d has fewer than two supported samples outside the clinical outage.',segment_i)
        if any(supported~=valid_range)
            fprintf(['  Segment %d: clinical outage excludes %d additional leading and ' ...
                '%d additional trailing scalp samples.\n'],segment_i, ...
                valid_range(1)-supported(1),supported(2)-valid_range(2))
        end
    end
    valid_ranges(segment_i, :) = valid_range;

    % 1. Convert every channel to double before filtering and resampling.
    processed_eeg_segment = double(eeg_segment_data{segment_i});

    % 2. Mean-center each channel to remove its constant (DC) offset.
    processed_eeg_segment = processed_eeg_segment - ...
        mean(processed_eeg_segment, 2);

    % 3. Apply the 80-dB zero-phase high-pass (0.15-Hz stop, 0.30-Hz pass).
    report_channel_progress = @(channel_i) fprintf( ...
        ['  Segment %d/%d, channel %d/%d (%s): ' ...
        'high-pass filtering\n'], ...
        segment_i, n_segments, channel_i, n_channels, ...
        char(aligned_eeg_channel_names(channel_i)));
    processed_eeg_segment = apply_eeg_highpass_filter( ...
        processed_eeg_segment, effective_hd_eeg_Fs, ...
        report_channel_progress);

    % 4. Apply integrated anti-aliasing and sample on the exact EDF grid.
    fprintf( ...
        ['  Segment %d/%d: exact-grid resampling all %d channels ' ...
        'started\n'], ...
        segment_i, n_segments, n_channels)
    resampled_segment = resample_with_antialiasing_kaiser_sinc( ...
        processed_eeg_segment, eeg_sample_span, ...
        round(target_sample_span), effective_hd_eeg_Fs, edf_Fs, ...
        source_offset, valid_range, segment_i, n_segments, knots, gap_samples);

    assert(size(resampled_segment, 2) == expected_sample_count, ...
        'resample_eeg_segments:UnexpectedResampledLength', ...
        ['Resampled EEG segment %d contains %d samples; the matched EDF ' ...
        'scalp interval requires %d samples.'], ...
        segment_i, size(resampled_segment, 2), expected_sample_count)
    resampled_eeg_segment_data{segment_i} = resampled_segment;

    if plot_sanity_check
        if ~isempty(gap_samples)
            % Use a contiguous interval on both grids. Including padding
            % would dilute the Welch spectrum and misrepresent the trace.
            starts = max(valid_range(1),[valid_range(1);gap_samples(:,2)+1]);
            stops = min(valid_range(2),[gap_samples(:,1);valid_range(2)]);
            [~,longest] = max(stops-starts);
            valid_range = [starts(longest) stops(longest)];
            fprintf('  Segment %d: resampling QA uses uninterrupted EDF seconds %.3f to %.3f.\n', ...
                segment_i,(valid_range(1)-1)/edf_Fs,(valid_range(2)-1)/edf_Fs)
        end
        output_time_sec = ((valid_range(1) - 1):(valid_range(2) - 1))' ...
            / edf_Fs;
        plot_context_sample_span = min( ...
            round(10 * 60 * edf_Fs), diff(valid_range));
        trace_sample_span = min( ...
            round(30 * edf_Fs), plot_context_sample_span);
        first_output_plot_sample = valid_range(1) - 1 + floor( ...
            (plot_context_sample_span - trace_sample_span) / 2);
        last_output_plot_sample = ...
            first_output_plot_sample + trace_sample_span;
        trace_start_sec = first_output_plot_sample / edf_Fs;
        trace_end_sec = last_output_plot_sample / edf_Fs;
        plot_bounds = source_samples([first_output_plot_sample last_output_plot_sample], ...
            source_offset, effective_hd_eeg_Fs, edf_Fs, knots);
        first_input_plot_sample = max(0, floor(plot_bounds(1)));
        last_input_plot_sample = min(eeg_sample_span, ceil(plot_bounds(2)));
        % Apply the same Kaiser anti-aliasing response on the unchanged
        % input grid so the trace comparison isolates resampling effects.
        antialiased_eeg_segment = apply_antialiasing_filter( ...
            processed_eeg_segment, eeg_sample_span, ...
            first_input_plot_sample, last_input_plot_sample, ...
            effective_hd_eeg_Fs, edf_Fs);
        input_time_sec = edf_seconds((first_input_plot_sample:last_input_plot_sample)', ...
            source_offset, effective_hd_eeg_Fs, knots);
        [sanity_figure_handles.trace(segment_i), ...
            sanity_figure_handles.spectrum(segment_i)] = ...
            plot_resampling_sanity_checks( ...
            antialiased_eeg_segment, ...
            resampled_eeg_segment_data{segment_i}, valid_range, ...
            input_time_sec, output_time_sec, ...
            trace_start_sec, trace_end_sec, ...
            aligned_eeg_channel_names, edf_Fs, segment_i);
    end
end

assert(numel(resampled_eeg_segment_data) == height(matched_segments), ...
    'Resampling did not return one HD-EEG cell per matched segment.')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% END OF RESAMPLE_EEG_SEGMENTS (MAIN FUNCTION)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end

%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ADDITIONAL HELPER FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function pos = source_samples(output_index, source_offset, hd_rate, edf_Fs, knots)
if isempty(knots)
    pos = source_offset + output_index * hd_rate / edf_Fs;
else
    % Only the clock is interpolated here. The signal is sampled once.
    pos = interp1(knots(:,1), knots(:,2), output_index / edf_Fs, 'linear');
end
end

function t = edf_seconds(source_index, source_offset, hd_rate, knots)
if isempty(knots)
    t = (source_index - source_offset) / hd_rate;
else
    % Out-of-segment times are clipped below when computing support.
    t = interp1(knots(:,2), knots(:,1), source_index, 'linear', 'extrap');
end
end

function valid_range = supported_range(source_offset, hd_rate, ...
    eeg_sample_span, edf_Fs, sample_count, segment_i, knots)

% Intersect the trigger span with the inverse image of the HD segment.
% Round inward on the scalp grid, allowing for endpoint arithmetic only.
tolerance = 10 * eps(sample_count);
bounds = edf_seconds([0 eeg_sample_span], source_offset, hd_rate, knots) * edf_Fs;
first = max(0, ceil(bounds(1) - tolerance));
last = min(sample_count - 1, floor(bounds(2) + tolerance));
assert(last > first, 'resample_eeg_segments:InsufficientOverlap', ...
    'Segment %d has fewer than two supported EDF samples.', segment_i)
valid_range = [first last] + 1;

end

%%
function resampled_data = resample_with_antialiasing_kaiser_sinc( ...
    data, input_sample_span, output_sample_span, ...
    effective_hd_eeg_Fs, edf_Fs, source_offset, ...
    valid_range, segment_i, n_segments, knots, gap_samples)

[normalized_cutoff, kernel_offset, kernel_window] = ...
    design_antialiasing_kaiser_sinc(effective_hd_eeg_Fs, edf_Fs);
output_block_size = 4096;
next_progress_percent = 10;
resampled_data = zeros( ...
    size(data, 1), output_sample_span + 1, 'double');

first_valid = valid_range(1) - 1;
last_valid = valid_range(2) - 1;
for first_output_index = first_valid:output_block_size:last_valid
    output_index = (first_output_index:min( ...
        first_output_index + output_block_size - 1, ...
        last_valid))';
    if ~isempty(gap_samples)
        % Leave the outage at zero without evaluating any fractional
        % sample position across the timing discontinuity.
        masked = any(output_index >= gap_samples(:,1)' & output_index < gap_samples(:,2)',2);
        output_index(masked) = [];
        if isempty(output_index), continue, end
    end
    source_position = source_samples(output_index, source_offset, ...
        effective_hd_eeg_Fs, edf_Fs, knots);
    % Only roundoff at supported endpoints can exceed the input span.
    % Reflect kernel taps within this segment, never a missing center.
    source_position = min(input_sample_span, max(0, source_position));

    % Center on the nearest input sample, keeping every fractional delay
    % within one-half sample of the center of the fixed Kaiser window.
    source_center = round(source_position);
    fractional_position = source_position - source_center;
    distance_from_target = fractional_position - kernel_offset;
    % This is the antialiasing low-pass and fractional-delay interpolator
    % in one kernel. NORMALIZED_CUTOFF scales both the sinc argument and
    % its amplitude; omitting that scaling would instead interpolate the
    % full input bandwidth and would alias frequencies above 128 Hz.
    interpolation_weight = normalized_cutoff * ...
        sinc(normalized_cutoff * distance_from_target) .* ...
        kernel_window;
    interpolation_weight = interpolation_weight ./ ...
        sum(interpolation_weight, 2);

    source_index = source_center + kernel_offset;
    source_index = reflect_sample_index( ...
        source_index, input_sample_span) + 1;

    for channel_i = 1:size(data, 1)
        source_sample = reshape( ...
            data(channel_i, source_index(:)), size(source_index));
        resampled_data(channel_i, output_index + 1) = ...
            sum(source_sample .* interpolation_weight, 2)';
    end

    completed_percent = floor(100 * ...
        (output_index(end) - first_valid + 1) / (last_valid - first_valid + 1));
    if completed_percent >= next_progress_percent
        fprintf( ...
            ['  Segment %d/%d: exact-grid resampling %d%% ' ...
            'complete\n'], ...
            segment_i, n_segments, completed_percent)
        next_progress_percent = 10 * ...
            (floor(completed_percent / 10) + 1);
    end
end

end

%%
function filtered_data = apply_antialiasing_filter( ...
    data, input_sample_span, first_output_sample, last_output_sample, ...
    effective_hd_eeg_Fs, edf_Fs)

[normalized_cutoff, kernel_offset, kernel_window] = ...
    design_antialiasing_kaiser_sinc(effective_hd_eeg_Fs, edf_Fs);
filter_weight = normalized_cutoff * ...
    sinc(-normalized_cutoff * kernel_offset) .* kernel_window;
filter_weight = filter_weight / sum(filter_weight);

% Compute only the input-grid samples shown in the trace plot. Reflecting
% against the full segment span makes these samples identical to evaluating
% the resampling kernel at the corresponding integer input positions.
padded_sample_index = (first_output_sample + kernel_offset(1)): ...
    (last_output_sample + kernel_offset(end));
padded_sample_index = reflect_sample_index( ...
    padded_sample_index, input_sample_span) + 1;
filtered_data = conv2( ...
    data(:, padded_sample_index), fliplr(filter_weight), 'valid');

end

%%
function [normalized_cutoff, kernel_offset, kernel_window] = ...
    design_antialiasing_kaiser_sinc(effective_hd_eeg_Fs, edf_Fs)

% Use the tightest normalized pass and stop edges across the entire
% segment. A single kernel covers both sides of every rate change.
design_Fs = min(effective_hd_eeg_Fs);
passband_Hz = 120;
stopband_Hz = edf_Fs / 2 * (design_Fs / max(effective_hd_eeg_Fs));
attenuation_dB = 80;
deviation = 10 ^ (-attenuation_dB / 20);

assert(passband_Hz < stopband_Hz && ...
    stopband_Hz < design_Fs / 2, ...
    'resample_eeg_segments:InvalidAntialiasingBand', ...
    ['The antialiasing passband must end below the EDF Nyquist ' ...
    'frequency, which must be below the effective HD-EEG Nyquist.'])

% KAISERORD sets the transition width, ripple, and Kaiser beta. Making the
% order even gives an integer half-length for the symmetric kernel. At
% approximately 500 Hz this produces a 315-tap kernel centered
% at 124 Hz between the requested 120-Hz and 128-Hz band edges.
[filter_order, normalized_cutoff, kaiser_beta] = kaiserord( ...
    [passband_Hz stopband_Hz], [1 0], ...
    [deviation deviation], design_Fs);
filter_order = filter_order + mod(filter_order, 2);
half_kernel_length = filter_order / 2;
kernel_offset = -half_kernel_length:half_kernel_length;
kernel_window = kaiser(filter_order + 1, kaiser_beta)';

end

%%
function reflected_index = reflect_sample_index( ...
    zero_based_index, sample_span)

reflection_period = 2 * sample_span;
reflected_index = mod(zero_based_index, reflection_period);
is_reflected = reflected_index > sample_span;
reflected_index(is_reflected) = ...
    reflection_period - reflected_index(is_reflected);

end

%%
function [trace_figure_handle, spectrum_figure_handle] = ...
    plot_resampling_sanity_checks( ...
    antialiased_input_segment, resampled_segment, valid_range, ...
    input_time_sec, resampled_time_sec, ...
    trace_start_sec, trace_end_sec, ...
    aligned_eeg_channel_names, edf_Fs, segment_i)

plot_channel_names = [ ...
    "Fp1", "Fp2", "F3", "F4", "C3", ...
    "C4", "O1", "O2", "M1", "M2"];
[has_channel, channel_index] = ismember( ...
    lower(plot_channel_names), lower(aligned_eeg_channel_names));
if ~all(has_channel)
    missing_names = strjoin(plot_channel_names(~has_channel), ', ');
    error('resample_eeg_segments:MissingPlotChannel', ...
        'Required sanity-plot channel(s) not found: %s.', missing_names)
end

valid_data = resampled_segment(channel_index, valid_range(1):valid_range(2));
trace_figure_handle = plot_time_trace_comparison( ...
    antialiased_input_segment(channel_index, :), ...
    valid_data, ...
    input_time_sec, resampled_time_sec, ...
    trace_start_sec, trace_end_sec, ...
    plot_channel_names, segment_i);
spectrum_figure_handle = plot_welch_spectra( ...
    valid_data, ...
    plot_channel_names, edf_Fs, segment_i);

end

%%
function figure_handle = plot_time_trace_comparison( ...
    antialiased_input_segment, resampled_segment, ...
    input_time_sec, resampled_time_sec, ...
    trace_start_sec, trace_end_sec, channel_names, segment_i)

use_input = input_time_sec >= trace_start_sec & ...
    input_time_sec <= trace_end_sec;
use_resampled = resampled_time_sec >= trace_start_sec & ...
    resampled_time_sec <= trace_end_sec;
input_color = [0, 0.4470, 0.7410];
resampled_color = [0.8500, 0.3250, 0.0980];

figure_handle = figure('Color', 'w');
axes_handles = gobjects(numel(channel_names), 1);

for channel_i = 1:numel(channel_names)
    axes_handles(channel_i) = subplot( ...
        5, 2, channel_i, 'Parent', figure_handle);
    plot(axes_handles(channel_i), ...
        input_time_sec(use_input), ...
        antialiased_input_segment(channel_i, use_input), ...
        'Color', input_color, 'LineWidth', 1.25, ...
        'DisplayName', ...
        'Mean-centered + high-pass + anti-alias-filtered input')
    hold(axes_handles(channel_i), 'on')
    plot(axes_handles(channel_i), ...
        resampled_time_sec(use_resampled), ...
        resampled_segment(channel_i, use_resampled), ...
        'Color', resampled_color, 'LineWidth', 0.75, ...
        'DisplayName', 'Resampled')
    hold(axes_handles(channel_i), 'off')
    axes_handles(channel_i).InteractionOptions.DatatipsSupported = 'off';
    title(axes_handles(channel_i), channel_names(channel_i))
    set(axes_handles(channel_i), 'FontSize', 10)
    grid(axes_handles(channel_i), 'on')

    if mod(channel_i, 2) == 1
        ylabel(axes_handles(channel_i), 'Amplitude')
    end
    if channel_i >= 9
        xlabel(axes_handles(channel_i), 'EDF time (sec)')
    end
end

legend(axes_handles(1), 'show', 'Location', 'best')
linkaxes(axes_handles, 'x')
xlim(axes_handles(1), [trace_start_sec, trace_end_sec])
sgtitle(figure_handle, sprintf( ...
    ['Anti-alias-filtered input and resampled HD-EEG: segment %d, ' ...
    '%.1f-%.1f sec'], ...
    segment_i, trace_start_sec, trace_end_sec), 'FontSize', 16)

end

%%
function figure_handle = plot_welch_spectra( ...
    resampled_segment, channel_names, edf_Fs, segment_i)

window_samples = min(round(4 * edf_Fs), size(resampled_segment, 2));
welch_window = hamming(window_samples, 'periodic');
overlap_samples = floor(window_samples / 2);
nfft = max(256, 2 ^ nextpow2(window_samples));
line_colors = lines(numel(channel_names));

figure_handle = figure('Color', 'w');
ax = axes('Parent', figure_handle, 'Tag', 'resample_welch_spectrum_axes');
hold(ax, 'on')

for channel_i = 1:numel(channel_names)
    [power_density, frequency] = pwelch( ...
        double(resampled_segment(channel_i, :)), ...
        welch_window, overlap_samples, nfft, edf_Fs);
    plot(ax, frequency, ...
        10 * log10(max(power_density, realmin('double'))), ...
        'Color', line_colors(channel_i, :), ...
        'LineWidth', 1, ...
        'DisplayName', channel_names(channel_i))
end

hold(ax, 'off')
set(ax, 'FontSize', 14)
xlim(ax, [0, edf_Fs / 2])
xlabel(ax, 'Frequency (Hz)')
ylabel(ax, 'Power/frequency (dB/Hz)')
title(ax, sprintf( ...
    'Welch spectra of resampled HD-EEG: segment %d', segment_i), ...
    'FontSize', 18)
legend(ax, 'show', 'Location', 'best', 'NumColumns', 2)
grid(ax, 'on')

end
