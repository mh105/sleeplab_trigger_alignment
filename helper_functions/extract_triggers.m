function [eeg_input, edf_input, figure_handle] = ...
    extract_triggers(eeg_input, edf_input, plot_intervals)
if nargin < 3
    plot_intervals = false;
end
figure_handle = gobjects(0);

%% Compute the total durations
eeg_input.dur_hr = eeg_input.EEG.pnts / eeg_input.Fs / (60*60);
edf_input.dur_hr = length(edf_input.DC_trace) / edf_input.trigger_Fs / (60*60);

%% build trigger table from the HD-EEG data
EEG = eeg_input.EEG;

event_idx = (1:numel(EEG.event))';
latency = [EEG.event.latency]';
raw_event_text = arrayfun(@(ev) string(ev.type), EEG.event)';
event_type = strip(raw_event_text);
event_code = strip(extractBefore(event_type + ",", ","));

is_impedance = contains(lower(event_type), "impedance");
is_boundary = strcmpi(event_type, "boundary");
is_manual_annotation = event_code == "1000";
is_amplifier_disconnect = event_code == "9001";
is_amplifier_reconnect = event_code == "9002";
is_amplifier_event = is_amplifier_disconnect | is_amplifier_reconnect;

% Keep amplifier markers out of the canonical trigger stream, but preserve
% their raw text and trigger anchors in a sidecar for matching and auditing.

% Remove the initial validation sequence: 1, 2, 4, 8, 16, 32, 64
candidate_idx = find( ...
    ~is_impedance & ~is_boundary & ~is_manual_annotation & ~is_amplifier_event);
validation_pattern = ["1"; "2"; "4"; "8"; "16"; "32"; "64"];

assert(numel(candidate_idx) >= numel(validation_pattern), ...
    'Not enough non-impedance/non-boundary EEG events to contain validation sequence.')

validation_idx = candidate_idx(1:numel(validation_pattern));
assert(isequal(event_type(validation_idx), validation_pattern), ...
    'Initial EEG validation trigger sequence does not match 1,2,4,8,16,32,64.')

is_validation = false(size(event_type));
is_validation(validation_idx) = true;

use_alignment = ~( ...
    is_impedance | is_boundary | is_manual_annotation | ...
    is_validation | is_amplifier_event);

% After filtering, alignment triggers should only be 63 or 64
unexpected_types = setdiff(unique(event_type(use_alignment)), ["63"; "64"]);
assert(isempty(unexpected_types), ...
    'extract_triggers:UnexpectedEEGEventType', ...
    'Unexpected EEG event type(s) remain after filtering.')

eeg_alignment_event_table = table( ...
    event_idx(use_alignment), ...
    latency(use_alignment), ...
    event_type(use_alignment), ...
    'VariableNames', {'event_idx', 'latency', 'type'});

amplifier_interruptions = build_amplifier_interruptions( ...
    event_idx, latency, raw_event_text, ...
    is_amplifier_disconnect, is_amplifier_reconnect, ...
    eeg_alignment_event_table);

% Sanity check: remaining 64 triggers should occur in runs of exactly 4
is64 = eeg_alignment_event_table.type == "64";
run_edges = diff([false; is64; false]);
run_start = find(run_edges == 1);
run_end = find(run_edges == -1) - 1;
run_lengths = run_end - run_start + 1;

assert(all(run_lengths == 4), ...
    'One or more post-validation 64-trigger runs does not have length 4.')

% store the event table and trigger index in samples
eeg_input.event_table = eeg_alignment_event_table;
eeg_input.trig_index = eeg_input.event_table.latency;
eeg_input.amplifier_interruptions = amplifier_interruptions;

if ~isempty(amplifier_interruptions)
    disp('HD-EEG amplifier interruptions:')
    disp(amplifier_interruptions(:, { ...
        'interruption_id', 'pairing_status', ...
        'disconnect_raw_event_index', 'reconnect_raw_event_index', ...
        'eeg_start_anchor_event_index', 'eeg_end_anchor_event_index'}), false)
end

%% build trigger table from EDF trigger channel
zero_tolerance = 1;
DC_channel_trace = edf_input.DC_trace(:);
is_trigger_sample = DC_channel_trace > zero_tolerance;

trigger_edges = diff([false; is_trigger_sample; false]);
trigger_latency = find(trigger_edges == 1);
trigger_offset = find(trigger_edges == -1) - 1;

trigger_voltage_ranges = [
    5 6
    11 12.1
    18 19
    24 25
    30 31
    36 37
    42 43];
trigger_codes = ["1"; "2"; "4"; "8"; "16"; "63"; "64"];

split_63_64_min_samples = 3;
range_63 = trigger_voltage_ranges(trigger_codes == "63", :);
range_64 = trigger_voltage_ranges(trigger_codes == "64", :);
split_trigger_latency = zeros(0, 1);
split_trigger_offset = zeros(0, 1);
split_63_64_count = 0;

for trigger_i = 1:numel(trigger_latency)
    trigger_values = DC_channel_trace(trigger_latency(trigger_i):trigger_offset(trigger_i));
    in_63_range = trigger_values >= range_63(1) & trigger_values <= range_63(2);
    in_64_range = trigger_values >= range_64(1) & trigger_values <= range_64(2);

    range_63_edges = diff([false; in_63_range; false]);
    range_63_start = find(range_63_edges == 1);
    range_63_end = find(range_63_edges == -1) - 1;
    range_63_lengths = range_63_end - range_63_start + 1;
    valid_63_runs = range_63_lengths >= split_63_64_min_samples;

    range_64_edges = diff([false; in_64_range; false]);
    range_64_start = find(range_64_edges == 1);
    range_64_end = find(range_64_edges == -1) - 1;
    range_64_lengths = range_64_end - range_64_start + 1;
    valid_64_runs = range_64_lengths >= split_63_64_min_samples;

    split_63_end = [];
    split_64_start = [];
    for run_i = find(valid_64_runs)'
        prior_63_run = find(valid_63_runs & range_63_end < range_64_start(run_i), 1, 'last');
        if ~isempty(prior_63_run)
            split_63_end = range_63_end(prior_63_run);
            split_64_start = range_64_start(run_i);
            break
        end
    end

    if isempty(split_64_start)
        split_trigger_latency(end + 1, 1) = trigger_latency(trigger_i); %#ok<*AGROW>
        split_trigger_offset(end + 1, 1) = trigger_offset(trigger_i);
    else
        split_trigger_latency(end + 1, 1) = trigger_latency(trigger_i);
        split_trigger_offset(end + 1, 1) = trigger_latency(trigger_i) + split_63_end - 1;
        split_trigger_latency(end + 1, 1) = trigger_latency(trigger_i) + split_64_start - 1;
        split_trigger_offset(end + 1, 1) = trigger_offset(trigger_i);
        split_63_64_count = split_63_64_count + 1;
    end
end

trigger_latency = split_trigger_latency;
trigger_offset = split_trigger_offset;
fprintf('EDF merged 63-to-64 trigger chunks split: %d\n', split_63_64_count);

trigger_max_value = nan(numel(trigger_latency), 1);
for trigger_i = 1:numel(trigger_latency)
    trigger_values = DC_channel_trace(trigger_latency(trigger_i):trigger_offset(trigger_i));
    trigger_max_value(trigger_i) = max(trigger_values);
end

trigger_type = repmat("orphan", numel(trigger_latency), 1);
for trigger_i = 1:numel(trigger_codes)
    in_range = trigger_max_value >= trigger_voltage_ranges(trigger_i, 1) & ...
        trigger_max_value <= trigger_voltage_ranges(trigger_i, 2);
    trigger_type(in_range) = trigger_codes(trigger_i);
end

ambiguous_32_pattern = ["1"; "2"; "4"; "8"; "16"; "63"; "64"];
ambiguous_32_length = numel(ambiguous_32_pattern);
for trigger_i = 1:(numel(trigger_type) - ambiguous_32_length + 1)
    validation_idx = trigger_i:(trigger_i + ambiguous_32_length - 1);
    if isequal(trigger_type(validation_idx), ambiguous_32_pattern)
        trigger_type(validation_idx(6)) = "32";
    end
end

edf_trigger_table = table( ...
    trigger_latency, ...
    trigger_max_value, ...
    trigger_type, ...
    'VariableNames', {'latency', 'max_value', 'type'});

orphan_trigger_table = edf_trigger_table(edf_trigger_table.type == "orphan", :);
fprintf('EDF orphan triggers outside voltage mapping ranges: %d\n', height(orphan_trigger_table));

use_edf_alignment = edf_trigger_table.type ~= "orphan";

edf_validation_pattern = ["1"; "2"; "4"; "8"; "16"; "32"; "64"];
is_edf_validation = false(height(edf_trigger_table), 1);
validation_start_row = zeros(0, 1);
validation_end_row = zeros(0, 1);
for trigger_i = 1:(height(edf_trigger_table) - numel(edf_validation_pattern) + 1)
    validation_idx = trigger_i:(trigger_i + numel(edf_validation_pattern) - 1);
    if isequal(edf_trigger_table.type(validation_idx), edf_validation_pattern)
        is_edf_validation(validation_idx) = true;
        validation_start_row(end + 1, 1) = validation_idx(1);
        validation_end_row(end + 1, 1) = validation_idx(end);
    end
end

validation_sequences = table( ...
    edf_trigger_table.latency(validation_start_row), ...
    edf_trigger_table.latency(validation_end_row), ...
    'VariableNames', {'start_latency', 'end_latency'});
validation_sequence_count = height(validation_sequences);
fprintf('EDF validation trigger sequences found: %d\n', ...
    validation_sequence_count);
use_edf_alignment(is_edf_validation) = false;

% A complete validation sequence establishes the start of the trigger stream.
% Preserve 63/64 events between validation sequences for restart bookkeeping.
if validation_sequence_count > 0
    pre_validation_event_count = validation_start_row(1) - 1;
    use_edf_alignment(1:pre_validation_event_count) = false;
    fprintf('EDF trigger detections before first validation ignored: %d\n', ...
        pre_validation_event_count);

    is_pre_final_task = use_edf_alignment & ...
        edf_trigger_table.latency < validation_sequences.start_latency(end) & ...
        ~ismember(edf_trigger_table.type, ["63"; "64"]);
    use_edf_alignment(is_pre_final_task) = false;
    fprintf('EDF task triggers before final validation ignored: %d\n', ...
        sum(is_pre_final_task));
end

edf_is64 = edf_trigger_table.type == "64";
edf_run_edges = diff([false; edf_is64; false]);
edf_run_start = find(edf_run_edges == 1);
edf_run_end = find(edf_run_edges == -1) - 1;
edf_run_lengths = edf_run_end - edf_run_start + 1;

remove_64 = false(height(edf_trigger_table), 1);
for run_i = 1:numel(edf_run_lengths)
    is_validation_plus_four_64s = edf_run_lengths(run_i) == 5 && ...
        is_edf_validation(edf_run_start(run_i));
    if edf_run_lengths(run_i) ~= 4 && ~is_validation_plus_four_64s
        remove_64(edf_run_start(run_i):edf_run_end(run_i)) = true;
    end
end

non_four_64_trigger_table = edf_trigger_table(remove_64, :);
fprintf('EDF 64 triggers outside runs of exactly 4 removed: %d\n', height(non_four_64_trigger_table));
use_edf_alignment(remove_64) = false;

edf_alignment_event_table = edf_trigger_table(use_edf_alignment, :);

unexpected_edf_types = setdiff(unique(edf_alignment_event_table.type), ["63"; "64"]);
assert(isempty(unexpected_edf_types), ...
    'Unexpected EDF trigger type(s) remain after filtering.')

edf_is64 = edf_alignment_event_table.type == "64";
edf_run_edges = diff([false; edf_is64; false]);
edf_run_start = find(edf_run_edges == 1);
edf_run_end = find(edf_run_edges == -1) - 1;
edf_run_lengths = edf_run_end - edf_run_start + 1;

assert(all(edf_run_lengths == 4), ...
    'One or more post-validation EDF 64-trigger runs does not have length 4.')

if validation_sequence_count == 0
    last_validation_start_latency = NaN;
    last_validation_end_latency = NaN;
    pre_authoritative_validation_event_count = 0;
else
    last_validation_start_latency = validation_sequences.start_latency(end);
    last_validation_end_latency = validation_sequences.end_latency(end);
    pre_authoritative_validation_event_count = sum( ...
        edf_alignment_event_table.latency < last_validation_start_latency);
end

% store the event table and trigger index in samples
edf_input.event_table = edf_alignment_event_table;
edf_input.trig_index = edf_input.event_table.latency;
edf_input.validation_sequences = validation_sequences;
edf_input.validation_sequence_count = validation_sequence_count;
edf_input.last_validation_start_latency = last_validation_start_latency;
edf_input.last_validation_end_latency = last_validation_end_latency;
edf_input.pre_authoritative_validation_event_count = ...
    pre_authoritative_validation_event_count;

%% Extract trigger latencies and plot them
% Compute the latencies in seconds
eeg_trig_latency_sec = ...
    (eeg_alignment_event_table.latency - 1) ./ eeg_input.Fs;
edf_trig_latency_sec = ...
    (edf_alignment_event_table.latency - 1) ./ edf_input.trigger_Fs;

eeg_trig_diff_sec = diff(eeg_trig_latency_sec);
edf_trig_diff_sec = diff(edf_trig_latency_sec);

eeg_input.trig_diff_sec = eeg_trig_diff_sec;
edf_input.trig_diff_sec = edf_trig_diff_sec;

if plot_intervals
    figure_handle = figure;

    ax1 = subplot(3,1,1);
    plot(eeg_trig_diff_sec, '-o', 'Linewidth', 1)
    set(ax1, 'FontSize', 16)
    title('HD-EEG', 'FontSize', 24)
    ylabel('Duration (sec)')

    ax2 = subplot(3,1,2);
    plot(edf_trig_diff_sec, '-or', 'Linewidth', 1)
    set(ax2, 'FontSize', 16)
    title('Clinical EDF', 'FontSize', 24)
    ylabel('Duration (sec)')

    ax3 = subplot(3,1,3);
    hold on
    plot(eeg_trig_diff_sec, '-o', 'Linewidth', 1)
    plot(edf_trig_diff_sec, '-or', 'Linewidth', 1)
    set(ax3, 'FontSize', 16)
    legend('EEG', 'EDF', 'FontSize', 20)
    title('Overlaid', 'FontSize', 24)
    ylabel('Duration (sec)')
    xlabel('Trigger difference interval index')

    axes_handles = [ax1, ax2, ax3];
    for axes_i = 1:numel(axes_handles)
        axes_handles(axes_i).InteractionOptions.DatatipsSupported = 'off';
    end
    linkaxes(axes_handles, 'xy')
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% END OF EXTRACT_TRIGGERS (MAIN FUNCTION)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end

%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ADDITIONAL HELPER FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function interruptions = build_amplifier_interruptions( ...
    event_idx, latency, raw_event_text, ...
    is_disconnect, is_reconnect, alignment_event_table)

marker_rows = find(is_disconnect | is_reconnect);
n_interruptions = sum(is_disconnect);
interruptions = empty_amplifier_interruption_table(n_interruptions);

open_disconnect_row = NaN;
interruption_i = 0;
for marker_row = marker_rows'
    if is_disconnect(marker_row)
        if isfinite(open_disconnect_row)
            error('extract_triggers:MalformedAmplifierSequence', ...
                ['An amplifier disconnect occurred before the preceding ' ...
                 'disconnect was reconnected.'])
        end
        open_disconnect_row = marker_row;
        continue
    end

    if ~isfinite(open_disconnect_row)
        error('extract_triggers:MalformedAmplifierSequence', ...
            'An amplifier reconnect occurred without an open disconnect.')
    end
    if latency(marker_row) < latency(open_disconnect_row)
        error('extract_triggers:MalformedAmplifierSequence', ...
            'An amplifier reconnect precedes its disconnect latency.')
    end

    interruption_i = interruption_i + 1;
    interruptions = set_interruption_row( ...
        interruptions, interruption_i, "paired", ...
        open_disconnect_row, marker_row, event_idx, latency, ...
        raw_event_text, alignment_event_table);
    open_disconnect_row = NaN;
end

if isfinite(open_disconnect_row)
    interruption_i = interruption_i + 1;
    interruptions = set_interruption_row( ...
        interruptions, interruption_i, "missing_reconnect", ...
        open_disconnect_row, NaN, event_idx, latency, ...
        raw_event_text, alignment_event_table);
end

assert(interruption_i == n_interruptions, ...
    'Every amplifier disconnect must create one interruption row.')

end


%%
function interruptions = set_interruption_row( ...
    interruptions, interruption_i, pairing_status, ...
    disconnect_row, reconnect_row, event_idx, latency, ...
    raw_event_text, alignment_event_table)

disconnect_latency = double(latency(disconnect_row));
interruptions.interruption_id(interruption_i) = interruption_i;
interruptions.pairing_status(interruption_i) = pairing_status;
interruptions.disconnect_raw_event_index(interruption_i) = ...
    event_idx(disconnect_row);
interruptions.disconnect_latency(interruption_i) = disconnect_latency;
interruptions.disconnect_event_text(interruption_i) = ...
    raw_event_text(disconnect_row);

if isfinite(reconnect_row)
    reconnect_latency = double(latency(reconnect_row));
    interruptions.reconnect_raw_event_index(interruption_i) = ...
        event_idx(reconnect_row);
    interruptions.reconnect_latency(interruption_i) = reconnect_latency;
    interruptions.reconnect_event_text(interruption_i) = ...
        raw_event_text(reconnect_row);
else
    reconnect_latency = NaN;
end

trigger_latency = double(alignment_event_table.latency);
start_anchor = find( ...
    trigger_latency <= disconnect_latency, 1, 'last');
if ~isempty(start_anchor)
    interruptions.eeg_start_anchor_event_index(interruption_i) = ...
        start_anchor;
    interruptions.eeg_start_anchor_latency(interruption_i) = ...
        trigger_latency(start_anchor);
end

if isfinite(reconnect_latency)
    end_anchor = find( ...
        trigger_latency >= reconnect_latency, 1, 'first');
    if ~isempty(end_anchor)
        interruptions.eeg_end_anchor_event_index(interruption_i) = ...
            end_anchor;
        interruptions.eeg_end_anchor_latency(interruption_i) = ...
            trigger_latency(end_anchor);
    end
end

end


%%
function interruptions = empty_amplifier_interruption_table(n_rows)

interruptions = table( ...
    zeros(n_rows, 1), strings(n_rows, 1), ...
    nan(n_rows, 1), nan(n_rows, 1), strings(n_rows, 1), ...
    nan(n_rows, 1), nan(n_rows, 1), strings(n_rows, 1), ...
    nan(n_rows, 1), nan(n_rows, 1), ...
    nan(n_rows, 1), nan(n_rows, 1), ...
    'VariableNames', { ...
        'interruption_id', 'pairing_status', ...
        'disconnect_raw_event_index', 'disconnect_latency', ...
        'disconnect_event_text', ...
        'reconnect_raw_event_index', 'reconnect_latency', ...
        'reconnect_event_text', ...
        'eeg_start_anchor_event_index', 'eeg_start_anchor_latency', ...
        'eeg_end_anchor_event_index', 'eeg_end_anchor_latency'});

end
