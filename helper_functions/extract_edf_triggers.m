function edf_input = extract_edf_triggers(edf_input, report)
%EXTRACT_EDF_TRIGGERS Decode a trigger trace on its native sample grid.
%   Auto selection uses the same decoder as alignment, with reporting off
%   while evaluating candidates. DC_trace must already be on the TcPPG scale.

DC_channel_trace = edf_input.DC_trace(:);
[is_trigger_sample, idle] = edf_trigger_activity(DC_channel_trace, edf_input.trigger_Fs);
edf_input.idle_runs = idle;
if report && ~isempty(idle)
    fprintf('EDF elevated trigger baseline detected. Using idle level + 1 for pulse detection.\n')
    disp(idle)
end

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
if report
    fprintf('EDF merged 63-to-64 trigger chunks split: %d\n', split_63_64_count);
end

trigger_max_value = nan(numel(trigger_latency), 1);
trigger_type = repmat("orphan", numel(trigger_latency), 1);
peak_outside = false(size(trigger_type));
for trigger_i = 1:numel(trigger_latency)
    trigger_values = DC_channel_trace(trigger_latency(trigger_i):trigger_offset(trigger_i));
    trigger_max_value(trigger_i) = max(trigger_values);
    % Require a majority in one actual band. A single overshoot should
    % neither erase a plateau nor turn a lower pulse into a higher code.
    in_band = trigger_values >= trigger_voltage_ranges(:,1).' & ...
        trigger_values <= trigger_voltage_ranges(:,2).';
    supported = sum(in_band,1) > numel(trigger_values)/2;
    if any(supported)
        trigger_type(trigger_i) = trigger_codes(supported);
        peak_outside(trigger_i) = trigger_max_value(trigger_i) > trigger_voltage_ranges(supported,2);
    end
end
if report && any(peak_outside)
    fprintf('EDF pulses classified by plateau despite out-of-band peaks: %d\n',nnz(peak_outside))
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

if report
    fprintf('EDF orphan triggers outside voltage mapping ranges: %d\n', sum(edf_trigger_table.type == "orphan"));
end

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

% A raised idle can hide exactly the two lowest validation levels. In
% Auto this is provisional. extract_triggers checks the actual HD events
% before either clock path may use this start.
edf_input.masked_validation_latency = zeros(0,1);
if isempty(validation_start_row) && ~isempty(idle)
    start = masked_validation_start(trigger_type,trigger_latency,idle,edf_input.trigger_Fs);
    if ~isempty(start)
        validation_start_row = start;
        validation_end_row = start+4;
        is_edf_validation(start:start+4) = true;
        edf_trigger_table.type(start+3) = "32";
        edf_input.masked_validation_latency = trigger_latency(start:start+4);
    end
end

validation_sequences = table( ...
    edf_trigger_table.latency(validation_start_row), ...
    edf_trigger_table.latency(validation_end_row), ...
    'VariableNames', {'start_latency', 'end_latency'});
validation_sequence_count = height(validation_sequences);
if report
    fprintf('EDF validation trigger sequences found: %d\n', ...
        validation_sequence_count);
end
use_edf_alignment(is_edf_validation) = false;

% A complete validation sequence establishes the start of the trigger stream.
% Preserve 63/64 events between validation sequences for restart bookkeeping.
if validation_sequence_count > 0
    pre_validation_event_count = validation_start_row(1) - 1;
    use_edf_alignment(1:pre_validation_event_count) = false;
    if report
        fprintf('EDF trigger detections before first validation ignored: %d\n', ...
            pre_validation_event_count);
    end

    is_pre_final_task = use_edf_alignment & ...
        edf_trigger_table.latency < validation_sequences.start_latency(end) & ...
        ~ismember(edf_trigger_table.type, ["63"; "64"]);
    use_edf_alignment(is_pre_final_task) = false;
    if report
        fprintf('EDF task triggers before final validation ignored: %d\n', ...
            sum(is_pre_final_task));
    end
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

if report
    fprintf('EDF 64 triggers outside runs of exactly 4 removed: %d\n', sum(remove_64));
end
use_edf_alignment(remove_64) = false;

edf_alignment_event_table = edf_trigger_table(use_edf_alignment, :);

unexpected_edf_types = setdiff(unique(edf_alignment_event_table.type), ["63"; "64"]);
assert(isempty(unexpected_edf_types), ...
    'extract_edf_triggers:UnexpectedType', ...
    'Unexpected EDF trigger type(s) remain after filtering.')

edf_is64 = edf_alignment_event_table.type == "64";
edf_run_edges = diff([false; edf_is64; false]);
edf_run_start = find(edf_run_edges == 1);
edf_run_end = find(edf_run_edges == -1) - 1;
edf_run_lengths = edf_run_end - edf_run_start + 1;

assert(all(edf_run_lengths == 4), ...
    'extract_edf_triggers:InvalidBoundary', ...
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
% A leading match must not infer terminal silence by filtering out later
% detections, including orphans or incomplete runs of boundary pulses.
edf_input.rejected_after_validation_count = nnz(~use_edf_alignment & ...
    edf_trigger_table.latency > last_validation_end_latency);
edf_input.pre_authoritative_validation_event_count = ...
    pre_authoritative_validation_event_count;

end

function start = masked_validation_start(types,latency,idle,Fs)
% Full validations and restarts take precedence. Require a unique visible
% suffix, adjacent in the raw pulse list, followed by an intact quartet.
start = [];
suffix = ["4";"8";"16";"63";"64"];
candidates = find(types == "4");
candidates = candidates(candidates+4 <= numel(types));
candidates = candidates(arrayfun(@(k) isequal(types(k:k+4),suffix),candidates));
if numel(candidates) ~= 1
    return
end
k = candidates(1);
if k+8 > numel(types) || any(types(k+5:k+8) ~= "64") || ...
        (k+9 <= numel(types) && types(k+9) == "64")
    return
end
% The Stanford validation train steps every ~0.5 s. The idle cutoff must
% cover the whole code-2 band (through 12.1) and persist across startup.
if any(abs(diff(latency(k:k+4))/Fs-0.5) > 0.05) || ...
        ~any(idle.first_sample <= latency(k) & idle.last_sample >= latency(k+8) & ...
        idle.level+1 >= 12.1)
    return
end
start = k;
end
