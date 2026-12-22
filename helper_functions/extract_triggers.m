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
% The gap from validation distinguishes otherwise identical task cycles.
eeg_input.validation_end_latency = latency(validation_idx(end));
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
edf_input = extract_edf_triggers(edf_input, true);
if ~isempty(edf_input.masked_validation_latency)
    verify_masked_validation(edf_input,latency(validation_idx), ...
        eeg_alignment_event_table,eeg_input.Fs)
end

%% Extract trigger latencies and plot them
% Compute the latencies in seconds
eeg_trig_latency_sec = ...
    (eeg_alignment_event_table.latency - 1) ./ eeg_input.Fs;
edf_trig_latency_sec = ...
    (edf_input.event_table.latency - 1) ./ edf_input.trigger_Fs;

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
function verify_masked_validation(edf,hd_validation,task,hd_Fs)
id = 'extract_triggers:MaskedValidationMismatch';
assert(height(task) >= 4 && all(task.type(1:4) == "64"),id, ...
    'A masked EDF validation requires an opening HD-EEG quartet.')
% Compare all visible intervals, including the gap to the first task pulse.
visible = edf.masked_validation_latency;
edf_intervals = diff([visible;edf.event_table.latency(1:4)])/edf.trigger_Fs;
hd_intervals = diff([hd_validation(3:7);task.latency(1:4)])/hd_Fs;
tol = 2/min(edf.trigger_Fs,hd_Fs);
assert(all(hd_intervals > 0) && all(abs(edf_intervals-hd_intervals) <= tol),id, ...
    'Masked EDF validation or opening quartet disagrees with HD-EEG by more than %.3f ms.',1000*tol)
% Confirm the raised level was already present where 1 and 2 should be.
% Never invent EDF timestamps for those codes.
first = visible(1)-round((hd_validation(3)-hd_validation(1))/hd_Fs*edf.trigger_Fs);
idle = edf.idle_runs;
level = idle.level(idle.first_sample <= first & idle.last_sample >= visible(1));
assert(isscalar(level) && first < visible(1) && ...
    all(abs(edf.DC_trace(first:visible(1)-1)-level) <= 1),id, ...
    'The EDF idle level does not account for both missing validation codes.')
fprintf(['EDF validation codes 1 and 2 masked by idle level %.3f. ' ...
    'Verified 4,8,16,32,64 and opening quartet against HD-EEG (max difference %.3f ms).\n'], ...
    level,1000*max(abs(edf_intervals-hd_intervals)))
end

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
