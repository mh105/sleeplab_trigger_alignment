function [ figure_cleanup ] = align_recordings(subject_code, channel_overrides, trig_channel, usable_range)
%% Sleep and EEG Recording Alignment with Stochastic (all night) Triggers
% By default, align_recordings('sas_058') finds and scales the EDF trigger.
% Override HD-EEG sources with align_recordings('sas_046', {'C3', 'LL5'}).
% Select a trigger explicitly with align_recordings('sas_001', {}, 'TcPPG').
% Fourth argument: 'auto' (default), 'full', or [start end] seconds per
% matched segment. Only persistent terminal HD failure shortens auto checks.
% Select continuous or leading trigger alignment from observed coverage.
% Apply one physiological correction (including locally verified rate
% changes when present) over elapsed EDF time, preserving
% the separate trigger clocks and sample bounds across amplifier breaks.
% A supported change through the last trigger can require one additional
% linear change, checked separately within its own time interval.
% Prefer native Lm-Rm vs EDF M1-M2 and test every available comparison.
% A lone valid clock can be confirmed by pooling secondary waveforms
% before and after resampling. A repeatable ECG bias relative to scalp
% signals can be removed by position before refitting a continuous clock.
% Otherwise, test a constant adjustment on both halves of the night.
% An uncorroborated correction stops for review before output substitution.
% A synchronized clinical flatline can qualify for a verified offset
% change even inside a continuous trigger segment. Keep the shared drift.
% If all ordinary timing evidence disappears after a clinical outage,
% two methods can nominate a new center for the same narrow checks.
% An isolated auxiliary outage can instead interrupt just the trigger
% clock. Correct it from paired pulses and keep continuous HD support.
% Leading alignment requires full checks over projected trigger time.
% The EDF timeline is retained even when auto shortens checks for a
% continuous segment. Exclude any unvalidated tail from analysis.
% A timestamped diagnostics HDF5 file holds all physiology and usable
% range reports. Check the log for completion of the final EDF export.

if nargin < 2 || isempty(channel_overrides)
    channel_overrides = {};
end
if nargin < 3 || isempty(trig_channel)
    trig_channel = 'auto';
end
if nargin < 4
    usable_range = 'auto';
end
if ischar(channel_overrides) || isstring(channel_overrides) || iscell(trig_channel)
    error('align_recordings:ArgumentOrder', ...
        ['Pass channel_overrides second and trig_channel third. ' ...
         'Use align_recordings(subject_code) for automatic detection ' ...
         'or align_recordings(subject_code, {}, ''TcPPG'') for a named trigger.'])
end
if (ischar(usable_range) && isrow(usable_range)) || ...
        (isstring(usable_range) && isscalar(usable_range))
    range_mode = lower(string(usable_range));
    valid_range_input = any(strcmp(range_mode,{'auto','full'}));
else
    range_mode = "manual";
    valid_range_input = isnumeric(usable_range) && isreal(usable_range) && ...
        ismatrix(usable_range) && ~isempty(usable_range) && size(usable_range,2)==2 && ...
        all(isfinite(usable_range),'all') && all(usable_range(:,1) >= 0) && ...
        all(usable_range(:,2) > usable_range(:,1));
end
assert(valid_range_input,'align_recordings:InvalidUsableRange', ...
    ['Use ''auto'', ''full'' or one increasing [start end] row in seconds per segment. ' ...
     'The old logical no_bound_check argument has been removed.'])
figure_cleanup = {};

%% Configuration
dataDir = SleepEEG_addpath(matlabroot, 'sas');

if isempty(which('extract_triggers'))
    repo_root = fileparts(which('align_recordings'));
    addpath(genpath(fullfile(repo_root, 'helper_functions')))
end

% Validate override names and format before loading the recordings.
channel_mapping = get_hd_eeg_channel_mapping(channel_overrides);

fn_cnt = fullfile(dataDir, subject_code, 'raw', [subject_code '_sleep.cnt']);
fn_eeg = fullfile(dataDir, subject_code, 'set', [subject_code '_sleep_ds500_Z3.set']);
fn_edf = fullfile(dataDir, subject_code, 'clinical', [subject_code, '.edf']);
clinical_directory = fileparts(fn_edf);
execution_datetime = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
[recording_base,range_file,publish_diagnostics] = stage_alignment_diagnostics( ...
    clinical_directory,subject_code,execution_datetime);
diagnostic_cleanup = onCleanup(@() publish_diagnostics('partial'));
alignment_log_file = fullfile(clinical_directory, [subject_code '_alignment_' execution_datetime '.log']);
diary(alignment_log_file)
diary_cleanup = onCleanup(@() diary('off'));

% Different nights can have identical trigger schedules. Check both source
% headers before loading samples, searching for a trigger, or saving plots.
verify_acquisition_dates(fn_cnt, fn_edf);

edf_eeg_channel_names = {'Fp1', 'Fp2', 'F3', 'F4', 'C3', 'C4', 'O1', 'O2'};
aligned_eeg_channel_names = [edf_eeg_channel_names, {'M1', 'M2', 'VEOGL'}];

progress_steps = { ...
    'EDF trigger channel loaded'; ...
    'HD-EEG data loaded'; ...
    'Clinical EDF data loaded'; ...
    'Trigger clocks and required physiological checks completed'; ...
    'HD-EEG channels truncated'; ...
    'HD-EEG channels resampled'; ...
    'Aligned segments concatenated and padded'; ...
    'Final output EDF channels prepared'; ...
    'Final sanity checks completed'; ...
    'Aligned EDF saved'};
progress_step_count = numel(progress_steps);
mark_step_done = @(step_i) fprintf('  [%s%s] %2d/%d  [done] %s\n', repmat('=', 1, step_i), repmat('-', 1, progress_step_count - step_i), step_i, progress_step_count, progress_steps{step_i});

fprintf('\nAlignment checklist\n')
fprintf('Physiology: shared drift with clinical restart and local rate checks.\n')
fprintf('Usable range: %s\n',range_mode)
fprintf('  [%s] %2d/%d  [ ] Ready\n', repmat('-', 1, progress_step_count), 0, progress_step_count)

%% Load all data
% 1) Load the trigger channel from EDF file
use_auto = strcmpi(trig_channel, 'auto');
auto_label = '';
if use_auto
    % Reuse the original EDF at step 3. Only signalCell{1} is rescaled.
    [header_all, signalHeader_all, signalCell_all] = SleepEEG_loadedf(fn_edf);
    [signalCell, trigger_Fs, auto_label] = auto_trig_channel( ...
        header_all, signalHeader_all, signalCell_all);
else
    [header, signalHeader, signalCell] = SleepEEG_loadedf(fn_edf, {trig_channel});
    trigger_Fs = signalHeader.samples_in_record ./ header.data_record_duration;
    assert(trigger_Fs == 128, 'EDF trigger channel sampling rate is different from 128Hz.')
end
mark_step_done(1);

% 2) Load the HD-EEG data so we can get the trigger events
[filepath, filename_no_ext, ext] = fileparts(fn_eeg);
filename = [filename_no_ext ext];
EEG = ANT_interface_loadset(filename, filepath, false);
eeg_Fs = EEG.srate;
assert(eeg_Fs == 500, 'EEG sampling rate is different from 500Hz.')
mark_step_done(2);

% 3) Load all channels from EDF file if not already loaded during the search
if ~use_auto
    [header_all, signalHeader_all, signalCell_all] = SleepEEG_loadedf(fn_edf);
end
c3_index = strcmp({signalHeader_all.signal_labels}, 'C3');
edf_Fs = signalHeader_all(c3_index).samples_in_record / header_all.data_record_duration;
assert(edf_Fs == 256, 'EDF sampling rate is different from 256Hz.')
assert(numel(signalCell{1}) / numel(signalCell_all{c3_index}) == trigger_Fs / edf_Fs, 'Ratio of channel lengths does not match ratio of sampling rates.')
sanity_figure_handle = sanity_plot_EDF_data(signalHeader_all, signalCell_all, signalCell{1}, edf_Fs, trigger_Fs, auto_label);
figure_cleanup{end + 1} = save_and_track_alignment_figure(sanity_figure_handle, clinical_directory, subject_code, 3, 'clinical_trigger_c3_m1_e2');
mark_step_done(3);

%% Extract triggers from the two files and match by trigger intervals
% Create two structs to hold useful variables
[eeg_input, edf_input] = initialize_alignment_inputs(EEG, eeg_Fs, signalCell{1}, trigger_Fs, edf_Fs);

% 4.1) extract triggers from the HD-EEG events and EDF trigger channel
[eeg_input, edf_input, sanity_figure_handle] = extract_triggers(eeg_input, edf_input, true);
figure_cleanup{end + 1} = save_and_track_alignment_figure(sanity_figure_handle, clinical_directory, subject_code, 4, '1_trigger_intervals');

% 4.2-4.3) Select the path before matching. Fit only observed pairs.
[matched_segments,segment_residuals,trigger_mode,eeg_input,edf_input,match_plot,drift_plot] = ...
    align_trigger_clocks(eeg_input,edf_input,true);
figure_cleanup{end+1} = save_and_track_alignment_figure(match_plot, ...
    clinical_directory,subject_code,4,'2_trigger_alignment');
figure_cleanup{end+1} = save_and_track_alignment_figure(drift_plot, ...
    clinical_directory,subject_code,4,'3_clock_drift');

% The raw match and drift plots retain the two observed clocks. A verified
% auxiliary-only interruption does not imply that either recording stopped.
trigger_label = trig_channel;
if use_auto, trigger_label = auto_label; end
auxiliary = detect_auxiliary_outages(matched_segments,edf_input,header_all, ...
    signalHeader_all,signalCell_all,trigger_mode,trigger_label);
if ~isempty(auxiliary)
    raw_segments = matched_segments;
    raw_residuals = segment_residuals;
    writetable(auxiliary,[recording_base '_auxiliary_candidates.csv'])
    [matched_segments,segment_residuals,auxiliary] = correct_auxiliary_clock( ...
        raw_segments,raw_residuals,eeg_input,edf_input,auxiliary);
    fprintf('\n*** Corrected %d EDF auxiliary outage(s) using trigger times. Retaining HD data. ***\n',height(auxiliary))
    for j=1:height(auxiliary)
        fprintf(['  Runs %d and %d -> segment %d. DC outage %.3f to %.3f s. ' ...
            '%d missing pulse(s), measured DC step %+.2f ms.\n'], ...
            auxiliary.before_segment(j),auxiliary.after_segment(j),auxiliary.segment(j), ...
            auxiliary.flat_start_sec(j),auxiliary.flat_end_sec(j), ...
            auxiliary.missing_pulses(j),1000*auxiliary.shift_sec(j))
    end
    save([recording_base '_auxiliary.mat'],'raw_segments','raw_residuals','auxiliary','matched_segments')
end

% Choose the check interval independently of the physiological fit. Keep
% the full trigger table for both clock transformations and for output.
usable_intervals = [zeros(height(matched_segments),1),matched_segments.edf_duration_sec];
if range_mode == "auto"
    [usable_intervals, evidence] = detect_usable_range(matched_segments,eeg_input,channel_mapping);
    if isempty(evidence)
        fprintf('AUTO usable range unchanged. No terminal HD failure detected.\n')
    else
        s = height(matched_segments);
        fprintf(['\n*** AUTO USABLE RANGE SHORTENED in segment %d ***\n' ...
            'At least %d HD sources abnormal continuously from %.2f min through the end of the recording.\n' ...
            'Usable range for physiology and voltage checks: first %.2f of %.2f minutes in this segment.\n' ...
            'Exclude the unvalidated interval from analysis.\n\n'], ...
            s,evidence.min_channels,evidence.onset_sec/60,evidence.cutoff_sec/60,evidence.duration_sec/60)
        h = plot_usable_range(evidence,subject_code,s);
        figure_cleanup{end+1} = save_and_track_alignment_figure(h,clinical_directory, ...
            subject_code,4,sprintf('3_seg%02d_AUTO_SHORTENED_%s',s,execution_datetime));
    end
elseif range_mode == "manual"
    assert(size(usable_range,1) == height(matched_segments) && ...
        all(double(usable_range(:,2)) <= matched_segments.edf_duration_sec), ...
        'align_recordings:InvalidUsableRange', ...
        'Provide one [start end] row within each of the %d matched segments.',height(matched_segments))
    usable_intervals = double(usable_range);
end
range_report = matched_segments(:,{'segment_index','edf_duration_sec', ...
    'trigger_mode','trigger_count','last_pair_sec'});
range_report.projected_sec = range_report.edf_duration_sec-range_report.last_pair_sec;
range_report.mode = repmat(range_mode,height(matched_segments),1);
range_report.usable_start_sec = usable_intervals(:,1);
range_report.usable_end_sec = usable_intervals(:,2);
range_report.auto_shortened = range_mode == "auto" & ...
    range_report.usable_end_sec < range_report.edf_duration_sec;
range_report.physiology_window_sec = physiology_window_seconds(matched_segments);
range_report.physiology_status = repmat("unfitted",height(matched_segments),1);
range_report.recording_timing = repmat("pending",height(matched_segments),1);
range_report.timing_error = strings(height(matched_segments),1);
range_report.first_matched_edf_sample = 1+(matched_segments.edf_start_sample-1)*(edf_Fs/trigger_Fs);
range_report.last_matched_edf_sample = 1+(matched_segments.edf_end_sample-1)*(edf_Fs/trigger_Fs);
writetable(range_report,range_file)
fprintf('Usable ranges from each first matched trigger (diagnostics group /usable_range)\n')
disp(range_report,false)
if trigger_mode == "leading" && ~isequal(usable_intervals,[0 matched_segments.edf_duration_sec])
    error('align_recordings:IncompleteLeadingRange', ...
        ['Leading alignment requires physiology throughout the projected interval. ' ...
         'A shortened usable range cannot validate that projection.'])
end

% 4.4) Measure on each trigger clock. No measurement or filter crosses a break.
n_segments = height(matched_segments);
report_base = cell(n_segments,1);
[restarts,flatlines,observed] = detect_edf_restarts(matched_segments,edf_input,header_all, ...
    signalHeader_all,signalCell_all,trigger_mode);
origin = (matched_segments.edf_start_sample(1)-1)/trigger_Fs;
if ~isempty(observed)
    fprintf('\nClinical EDF flatlines lasting at least 1 s: %d observed, %d synchronous.\n', ...
        height(observed),size(flatlines,1))
    disp(observed,false)
    writetable(observed,[recording_base '_clinical_flatlines.csv'])
    if trigger_mode=="leading" && ~isempty(flatlines)
        error('align_recordings:LeadingClinicalOutage', ...
            'Clinical EDF interruption without continuous paired triggers. Review required.')
    end
end
if ~isempty(restarts)
    edf_input.clinical_outages_sec = origin+[restarts.flat_start_sec restarts.flat_end_sec];
    fprintf('Clinical restart boundaries to check for offset changes: %d.\n', ...
        height(restarts))
    disp(restarts,false)
    writetable(restarts,[recording_base '_restart_candidates.csv'])
end
% The initial pass is always the ordinary search. A retry needs an
% independently observed outage AND a loss of ordinary coverage. Never
% retry a failed drift, disagreement, review hold or delivery check.
measure_all = @(edf) measure_segments(matched_segments,eeg_input,edf, ...
    header_all,signalHeader_all,signalCell_all,channel_overrides,usable_intervals);
[measurements,qualities,polarities,pooled,clock] = measure_all(edf_input);
wide = plan_wide_search(flatlines,pooled,clock,range_report,usable_intervals);
if ~isempty(wide)
    s = wide.restart.after_segment;
    fprintf(['\n*** No ordinary matches after shared EDF interruption. ' ...
        'Testing +/-%.0f s in segment %d. ***\n'],wide_search_seconds(),s)
    writetable(pooled,[recording_base '_ordinary_windows.csv'])
    peaks = measure_wide_lags(matched_segments(s,:),eeg_input,edf_input,header_all, ...
        signalHeader_all,signalCell_all,channel_overrides,wide.centers);
    [candidate,checks] = select_wide_offset(peaks);
    writetable(peaks,[recording_base '_wide_peaks.csv'])
    writetable(checks,[recording_base '_wide_checks.csv'])
    disp(checks,false)
    save([recording_base '_wide.mat'],'wide','flatlines','peaks','checks','candidate')
    h = plot_wide_search(peaks,checks,candidate);
    figure_cleanup{end+1} = save_and_track_alignment_figure(h,clinical_directory, ...
        subject_code,4,'4_wide_search');
    if isempty(candidate)
        range_report.recording_timing(:) = "review required";
        range_report.timing_error(:) = "align_recordings:UnconfirmedWideSearch";
        writetable(range_report,range_file)
        error('align_recordings:UnconfirmedWideSearch', ...
            'No unique, replicated two-method delay after the clinical outage. Review required.')
    end
    restarts = wide.restart;
    restarts.coarse_sec = round(candidate.delay_sec);
    edf_input.wide_outage_sec = origin+[restarts.flat_start_sec restarts.flat_end_sec];
    edf_input.clinical_outages_sec = edf_input.wide_outage_sec;
    edf_input.coarse_sec = restarts.coarse_sec;
    fprintf(['*** %s agree near %+.3f s. Excluding EDF %.3f to %.3f s. ' ...
        'Remeasuring with the ordinary +/-%.1f s search centered at %+.0f s after recovery. ***\n'], ...
        strjoin(candidate.pairs,' and '),candidate.delay_sec,edf_input.wide_outage_sec, ...
        physiology_search_seconds(),restarts.coarse_sec)
    [measurements,qualities,polarities,pooled,clock] = measure_all(edf_input);
    candidate.centers = wide.centers;
    clock.wide_candidate = candidate;
end
clear measure_all
for s = 1:n_segments
    segment = matched_segments(s,:);
    usable_sec = usable_intervals(s,:);
    trigger_residuals = segment_residuals{s};
    report_base{s} = sprintf('%s_seg%02d',recording_base,s);
    writetable(trigger_residuals,[report_base{s} '_triggers.csv'])
    physiology_window_sec = range_report.physiology_window_sec(s);
    channel_quality = qualities{s};
    ecg_polarity = polarities(s);
    eog_polarity = clock.eog_polarity(s,:);
    ecg = measurements{s}(measurements{s}.pair == "ECG",:);
    fprintf(['Segment %d, %d s windows, ECG polarity %+.0f (0 = undecided). ' ...
        '%d accepted, %d opposite-polarity windows excluded.\n'], ...
        s,physiology_window_sec,ecg_polarity,nnz(ecg.status == "accepted"), ...
        nnz(ecg.status == "polarity mismatch"))
    eye_pairs = ["EOG_M2" "EOG_bipolar"];
    for j = 1:numel(eye_pairs)
        status = measurements{s}.status(measurements{s}.pair==eye_pairs(j));
        fprintf('  %s polarity %+.0f, %d accepted, %d opposite-polarity windows excluded.\n', ...
            eye_pairs(j),eog_polarity(j),nnz(status=="accepted"),nnz(status=="polarity mismatch"))
    end
    writetable(measurements{s},[report_base{s} '.csv'])
    for pair = physiology_pairs()
        recovered = measurements{s}.pair==pair & measurements{s}.masked;
        if any(recovered)
            accepted = recovered & measurements{s}.status=="accepted";
            fprintf('  %s clipping mask: %d/%d windows accepted, median retained %.1f%%.\n', ...
                pair,nnz(accepted),nnz(recovered),100*median(measurements{s}.retained_fraction(recovered)))
        end
    end
    writetable(channel_quality,[report_base{s} '_channels.csv'])
    if ~isempty(channel_quality)
        fprintf('Segment %d channel checks before cross-correlation (window counts)\n',s)
        disp(groupsummary(channel_quality,{'pair','system','channel','status'}),false)
    end
    save([report_base{s} '.mat'],'segment','trigger_residuals','channel_mapping', ...
        'channel_quality','trigger_Fs','edf_Fs','trigger_mode','range_mode', ...
        'usable_sec','ecg_polarity','eog_polarity','physiology_window_sec')
end

% 4.5) One additional physiological correction across elapsed EDF time.
clock.restarts = restarts;
if ~isempty(auxiliary)
    clock.auxiliary = removevars(auxiliary,{'pulse_sec','pulse_error_sec'});
end
range_report.start_sec = clock.start_sec;
writetable(pooled,[recording_base '_windows.csv'])
recording_fit = [];
regions = table();
ecg_checks = table();
% Repeat on uncovered intervals whenever a validated rate change is added.
% The callback is temporary. Never save native waveforms with a timing fit.
scan = @(prior,last,occupied) scan_drift_probes(prior,last,occupied,pooled,clock, ...
    trigger_mode,measurements,usable_intervals,matched_segments,eeg_input,edf_input, ...
    header_all,signalHeader_all,signalCell_all,channel_overrides);
[probes,terminal,failure] = scan({},[],zeros(0,3));
original_probes = probes;
% Read native positions on the original grid. Only a failed secondary
% ECG check can use these labels during ordinary clock selection.
position = [];
if isempty(failure) && any(pooled.pair=="ECG" & pooled.status=="accepted")
    [codes,episodes] = ecg_position_windows(pooled,matched_segments,edf_input, ...
        header_all,signalHeader_all,signalCell_all,range_report.physiology_window_sec);
    position = struct('codes',codes,'episodes',episodes,'widths',range_report.physiology_window_sec);
    position.locate = @(p,last) ecg_drift_positions(p,last,clock,matched_segments,edf_input, ...
        header_all,signalHeader_all,signalCell_all);
    % Only sparse paired evidence needs this additional waveform pass.
    % The callback is temporary. Neither the fit nor the saved clock owns it.
    position.fs = edf_Fs;
    position.collect = @(fit) collect_moments(fit.reference, ...
        secondary_sampling(fit,clock,usable_intervals),false,true,matched_segments, ...
        eeg_input,edf_input,header_all,signalHeader_all,signalCell_all, ...
        channel_overrides,usable_intervals,measurements,polarities);
end
try
    if isempty(failure)
        [recording_fit,probes,failure,restart_checks,terminal,original_probes] = ...
            fit_recording_drift(pooled,clock,probes,trigger_mode,terminal,position,scan);
        if isempty(failure) && ~isempty(wide)
            r = recording_fit.restarts;
            recording_fit.restarts.total_shift_sec = r.coarse_sec+r.shift_sec;
            restart_checks.total_shift_sec = recording_fit.restarts.total_shift_sec;
            recording_fit.restart_checks = restart_checks;
        end
        if ~isempty(restart_checks)
            writetable(restart_checks,[recording_base '_restarts.csv'])
        end
    end
catch exception
    if ~startsWith(exception.identifier,'fit_physiology_alignment:')
        rethrow(exception)
    end
    failure = exception;
end
clear scan
if isstruct(position), position = rmfield(position,{'collect','locate'}); end
if ~isempty(recording_fit)
    if ~isempty(recording_fit.sustained)
        fprintf('  %d sustained drift changes supported by multiple signals.\n',height(recording_fit.sustained))
        writetable(recording_fit.sustained,[recording_base '_sustained.csv'])
    end
    writetable(recording_fit.corroboration,[recording_base '_corroboration.csv'])
    disp(recording_fit.corroboration,false)
    if isfield(recording_fit,'restarts')
        r = recording_fit.restarts;
        for j = 1:height(r)
            if r.before_segment(j)==r.after_segment(j)
                fprintf('  Clinical outage inside trigger segment %d. Padding %.3f s. ', ...
                    r.after_segment(j),r.flat_end_sec(j)-r.flat_start_sec(j))
            else
                fprintf('  Clinical outage between trigger segments %d and %d. ', ...
                    r.before_segment(j),r.after_segment(j))
            end
            fprintf('EDF +%.3f to %.3f s. Offset change %+.2f ms pending delivery checks.\n', ...
                r.flat_start_sec(j),r.flat_end_sec(j),1000*r.shift_sec(j))
            if ~isempty(wide)
                fprintf('  Including the %+.0f s search center, the total restart shift is %+.6f s.\n', ...
                    r.coarse_sec(j),r.total_shift_sec(j))
            end
        end
    end
    % Check the original model before allowing any pooled adjustment.
    check_clock = @(fit) check_recording_clock(fit,clock,usable_intervals,pooled, ...
        matched_segments,measurements,eeg_input,terminal);
    [checked,failure] = check_clock(recording_fit);
end

% Assign positions to complete windows before any waveform pooling.
if ~isempty(recording_fit) && ~isempty(position)
    info = ecg_position_report(pooled,recording_fit,codes,episodes,range_report.physiology_window_sec);
    if isfield(recording_fit,'secondary_ecg') || isfield(recording_fit,'ecg_diagnostic')
        if isfield(recording_fit,'secondary_ecg')
            secondary = recording_fit.secondary_ecg;
            info.windows.expected_sec = secondary.windows.expected_sec;
            suffix = '_secondary_ecg';
        else
            secondary = recording_fit.ecg_diagnostic;
            suffix = '_ecg_diagnostic';
        end
        writetable(secondary.windows,[recording_base suffix '.csv'])
        if ~isempty(secondary.blocks)
            writetable(secondary.blocks,[recording_base suffix '_blocks.csv'])
        end
        recording_fit.ecg_bias_summary = ecg_bias_summary(recording_fit);
        report_ecg_bias(recording_fit.ecg_bias_summary,recording_base)
    elseif recording_fit.reference~="ECG"
        fprintf('  No supported ECG bias prediction. Keeping raw ECG residuals.\n')
    end
    if ~isempty(info.summary)
        recording_fit.ecg_position = info;
        fprintf('  ECG by position before calibration. Within-position drift difference over usable time %+.2f ms.\n', ...
            1000*info.drift_difference_sec)
        disp(info.summary,false)
        writetable(info.summary,[recording_base '_ecg_positions.csv'])
    end
end

% Position can bias the measured ECG peak. Estimate that bias from the
% simultaneous pooled scalp data, independently of the common clock.
position_refit = false;
extended_pool = false;
pool_pairs = strings(1,0);
if isempty(failure) && (recording_fit.review_required || recording_fit.reference=="ECG")
    pool_pairs = pooled_physiology_pairs(recording_fit);
    if ~any(polarities), pool_pairs(pool_pairs=="ECG") = []; end
    if ~isempty(pool_pairs)
        collect = @(sampling,extended,fragments) collect_moments(pool_pairs,sampling,extended,fragments, ...
            matched_segments,eeg_input,edf_input,header_all,signalHeader_all,signalCell_all, ...
            channel_overrides,usable_intervals,measurements,polarities);
        calibrate = recording_fit.reference=="ECG" && isfield(recording_fit,'ecg_position');
        samples = collect(checked.sampling,false,calibrate);
        if calibrate
            % Collect the extra sums once. They may only enter a second
            % calibration attempt, never corroboration or delivery.
            fragments = samples.fragment_n;
            samples = removevars(samples,'fragment_n');
            try
                for retry = [false true]
                    source = samples;
                    if retry
                        fprintf('  Retrying ECG bias estimation with pooled masked scalp fragments.\n')
                        source.fragment_n = fragments;
                    end
                    [summary,blocks] = measure_ecg_position_bias(pooled,source,codes,episodes,edf_Fs,recording_fit);
                    clear source
                    if ~isempty(blocks)
                        writetable(blocks,[recording_base '_position_blocks.csv'])
                        writetable(summary,[recording_base '_position_bias.csv'])
                    end
                    [candidate,estimates] = refit_ecg_positions(recording_fit,pooled,blocks);
                    if ~isempty(candidate) || ~any(fragments), break, end
                end
                if ~isempty(candidate)
                    writetable(estimates,[recording_base '_position_refit.csv'])
                    disp(estimates,false)
                    [trial,failure] = check_clock(candidate);
                    if isempty(failure)
                        fine_probes = label_gap_positions(original_probes,candidate, ...
                            matched_segments,edf_input,header_all,signalHeader_all,signalCell_all);
                        [trial_probes,failure] = verify_retained_drift(fine_probes,pooled,candidate);
                    end
                    if isempty(failure)
                        fprintf('  Position-corrected ECG measurements. Refit advance %+.2f ms, drift %+.3f ppm.\n', ...
                            1000*candidate.offset_sec,1e6*candidate.drift_sec_per_sec)
                        recording_fit = candidate;
                        if isfield(candidate,'restart_checks') && ~isempty(candidate.restart_checks)
                            writetable(candidate.restart_checks,[recording_base '_restarts.csv'])
                        end
                        checked = trial;
                        probes = trial_probes;
                        position_refit = true;
                        writetable(recording_fit.corroboration,[recording_base '_corroboration.csv'])
                        % Remeasure against the actual new clock. The first
                        % measurements cannot validate this new sampling map.
                        before_refit = samples;
                        before_refit.fragment_n = fragments;
                        samples = collect(checked.sampling,false,false);
                    end
                else
                    fprintf('  Insufficient reproducible position evidence for an ECG refit. Checking constant calibration.\n')
                end
            catch exception
                if ~startsWith(exception.identifier,'fit_physiology_alignment:'), rethrow(exception), end
                failure = exception;
            end
        end
        if isempty(failure)
            fprintf('  Testing pooled waveforms against the fixed %s correction.\n',recording_fit.reference)
            [recording_fit.pool,issue] = pool_physiology_evidence(samples,recording_fit,edf_Fs);
            if position_refit && ~isempty(issue) && strcmp(issue.identifier,'pool_physiology_evidence:InsufficientEvidence')
                fprintf('  Insufficient coverage. Testing pooled verification with 15 s of retained samples per minute.\n')
                extended_pool = true;
                samples = collect(checked.sampling,true,false);
                [recording_fit.pool,issue] = pool_physiology_evidence(samples,recording_fit,edf_Fs);
            end
            recording_fit.pool.extended = extended_pool;
            report_pool(recording_fit.pool,[recording_base '_pool.csv'])
            if position_refit
                comparison = compare_ecg_refit_pool(before_refit,recording_fit.pool,edf_Fs);
                clear before_refit
                recording_fit.ecg_position.pool_comparison = comparison;
                report_refit_pool(comparison,[recording_base '_position_refit_pool.csv'])
            end
            if isempty(issue)
                recording_fit.review_required = false;
                recording_fit.review_reason = "";
                recording_fit.review_id = "";
            elseif ~position_refit && strcmp(issue.identifier,'pool_physiology_evidence:InsufficientEvidence')
                pool_pairs = strings(1,0);
            else
                failure = issue;
            end
        end
        clear samples collect
    end
    if isempty(failure) && recording_fit.review_required
        failure = MException(char(recording_fit.review_id),'Human review required. %s',recording_fit.review_reason);
    end
end
if ~isempty(recording_fit) && isfield(recording_fit,'ecg_position')
    info = recording_fit.ecg_position;
    if isempty(failure) && recording_fit.reference=="ECG" && abs(info.drift_difference_sec)>.010
        [comparison,failure] = check_ecg_position_drift(recording_fit);
        recording_fit.ecg_position.comparison = comparison;
        if ~isempty(failure)
            recording_fit.review_required = true;
            recording_fit.review_id = string(failure.identifier);
            recording_fit.review_reason = string(failure.message);
        end
        if ~isempty(comparison)
            disp(comparison,false)
            writetable(comparison,[recording_base '_ecg_sensitivity.csv'])
        end
    end
end
if isempty(failure) && recording_fit.reference=="ECG" && ~isempty(pool_pairs) && ~position_refit
    proposed = calibrate_ecg_offset(recording_fit,pooled);
    c = proposed.ecg_calibration;
    if isfield(proposed,'ecg_position')
        % Keep the attempted scores on a rejected trial for diagnosis.
        % The validated clock below is the only path to activating them.
        recording_fit.ecg_position = proposed.ecg_position;
        recording_fit.ecg_position.active = false;
    end
    if c.adjustment_ms~=0
        % An optional adjustment cannot rescue a failed fit or invalidate
        % a local constraint. Keep the original if its extra margin is needed.
        [trial,issue] = check_clock(proposed);
        if isempty(issue)
            [trial_probes,issue] = verify_retained_drift(original_probes,pooled,proposed);
        end
        if isempty(issue)
            [trial_restarts,issue] = verify_edf_restarts(pooled,proposed);
        end
        if isempty(issue)
            recording_fit = proposed;
            checked = trial;
            probes = trial_probes;
            if ~isempty(trial_restarts)
                recording_fit.restart_checks = trial_restarts;
                writetable(trial_restarts,[recording_base '_restarts.csv'])
            end
        else
            c.adjustment_ms = 0;
            c.reason = "Original clock retained after " + string(issue.identifier);
        end
    end
    recording_fit.ecg_calibration = c;
    writetable(struct2table(c),[recording_base '_ecg_calibration.csv'])
    fprintf(['  ECG calibration (%s), %d %s blocks. Half estimates %+.2f / %+.2f ms, ' ...
        'held-out gains %+.2f / %+.2f ms. Advance %+.2f ms, adjustment %+.2f ms, final %+.2f ms.\n'], ...
        c.reason,c.blocks,c.source,c.first_ms,c.last_ms,c.first_gain_ms,c.last_gain_ms, ...
        c.original_ms,c.adjustment_ms,1000*recording_fit.offset_sec)
end
clear original_probes check_clock
if isfield(recording_fit,'ecg_position')
    info = recording_fit.ecg_position;
    if isfield(info,'scored_p95_sec')
        fprintf(['  ECG holdout after proposed calibration, raw p95 %.2f ms, ' ...
            'position-scored p95 %.2f ms. Frozen predictions for %d/%d observations, active %d.\n'], ...
            1000*info.raw_p95_sec,1000*info.scored_p95_sec, ...
            nnz(isfinite(info.windows.expected_sec)),height(info.windows),info.active)
    end
    writetable(info.windows,[recording_base '_ecg_position_windows.csv'])
end
if ~isempty(recording_fit)
    correction = checked.correction;
    sampling = checked.sampling;
    regions = checked.regions;
    ecg_checks = checked.ecg_checks;
    terminal = checked.terminal;
    if ~isempty(ecg_checks)
        writetable(ecg_checks,[recording_base '_ecg_checks.csv'])
    end
    if ~isempty(terminal) && isfield(terminal,'validation')
        writetable(terminal.validation,[recording_base '_terminal.csv'])
        disp(terminal.validation,false)
    end
    writetable(regions,[recording_base '_regions.csv'])
    disp(regions(regions.pair == recording_fit.reference | regions.status == "review" | ...
        regions.is_failure,:),false)
    range_report.reference_windows = regions.n(regions.kind == "segment" & ...
        regions.pair == recording_fit.reference);
    range_report.physiology_status(:) = "pending verification";
    range_report.physiology_status(range_report.reference_windows == 0) = "projected";
end
if ~isempty(auxiliary)
    auxiliary_checks = clock.auxiliary;
    if ~isempty(recording_fit), auxiliary_checks = checked.auxiliary; end
    writetable(auxiliary_checks,[recording_base '_auxiliary.csv'])
    disp(auxiliary_checks,false)
end
timing_figures = cell(1,n_segments);
for s = 1:n_segments
    segment = matched_segments(s,:);
    usable_sec = usable_intervals(s,:);
    timing = [];
    interruptions = [];
    if ~isempty(recording_fit)
        timing = correction(s);
        fprintf('Segment %d at EDF +%.2f min, local advance %+.2f ms, drift %+.3f ppm.\n', ...
            s,clock.start_sec(s)/60,1000*physiology_delay(timing,0),1e6*timing.drift_sec_per_sec)
        if range_report.reference_windows(s) == 0
            fprintf('  Projected from the recording-wide clock. No local %s windows.\n',timing.reference)
        end
        interruptions = checked.interruptions{s};
        writetable(interruptions,[report_base{s} '_interruptions.csv'])
    end
    save([report_base{s} '.mat'],'timing','interruptions','-append')
    h = plot_physiology_alignment(measurements{s},timing,segment.edf_duration_sec, ...
        s,segment_residuals{s},usable_sec,interruptions);
    timing_figures{s} = save_and_track_alignment_figure(h,clinical_directory, ...
        subject_code,4,sprintf('4_seg%02d_physiology',s));
end
figure_cleanup = [figure_cleanup timing_figures];
if ~isempty(failure)
    if ~isempty(recording_fit) && (failure.identifier==recording_fit.review_id || ...
            strcmp(failure.identifier,'align_recordings:WideSearchReview'))
        range_report.recording_timing(:) = "review required";
    else
        range_report.recording_timing(:) = "rejected";
    end
    fprintf('Physiological timing %s (%s). %s\n', ...
        range_report.recording_timing(1),failure.identifier,failure.message)
    range_report.timing_error(:) = string(failure.identifier);
end
writetable(range_report,range_file)
save([recording_base '.mat'],'recording_fit','clock','regions','failure','usable_intervals','probes','terminal','ecg_checks')
if ~isempty(terminal)
    h = plot_terminal_drift(terminal,failure);
    figure_cleanup{end+1} = save_and_track_alignment_figure(h,clinical_directory, ...
        subject_code,4,'6_terminal_drift');
end
for k = 1:numel(probes)
    probe = probes{k};
    s = probe.candidate.segment;
    timing = [];
    if ~isempty(recording_fit)
        timing = correction(s);
    end
    h = plot_drift_zone(probe,timing,[],measurements{s},channel_mapping,probes);
    figure_cleanup{end+1} = save_and_track_alignment_figure(h,clinical_directory, ...
        subject_code,4,sprintf('6_drift_zone%02d',k));
end
if ~isempty(failure)
    if ~isempty(auxiliary)
        save_auxiliary_plots(auxiliary,auxiliary_checks,pooled,recording_fit,[],clinical_directory,subject_code)
    end
    h = plot_recording_physiology(pooled,recording_fit,range_report,[],failure,ecg_checks);
    save_and_track_alignment_figure(h,clinical_directory,subject_code,4,'5_recording_physiology');
    throw(failure)
end
mark_step_done(4);

%% Truncate relevant HD-EEG channels to within segment sample bounds
% Preserve every trigger-supported segment, including those without local
% measurements. The temporary native Lm-Rm row is needed to verify both
% Mastoid and ECG, including local probes without regular accepted windows.
include_cardiac = any(ismember(pooled.pair,["ECG","Mastoid"]) & pooled.status=="accepted") || ...
    (~isempty(pool_pairs) && any(recording_fit.pool.windows.n>0 & ...
        ismember(recording_fit.pool.windows.pair,["ECG","Mastoid"]))) || ...
    any(cellfun(@(p) p.status=="accepted" && ismember(p.pair,["ECG","Mastoid"]),probes));
if ~isempty(terminal)
    include_cardiac = include_cardiac || ismember(terminal.pair,["ECG","Mastoid"]) || ...
        any(arrayfun(@(w) ismember(w.pair,["ECG","Mastoid"]),terminal.witnesses));
end
[eeg_segment_data,resampling_names] = truncate_eeg_segments(matched_segments, ...
    eeg_input,aligned_eeg_channel_names,channel_overrides,include_cardiac);
mark_step_done(5);

%% Resample HD-EEG signal into EDF sampling rate
if ~isempty(wide)
    save([recording_base '.mat'],'sampling','-append')
end
[resampled_eeg_segment_data,resampling_figure_handles,valid_ranges] = ...
    resample_eeg_segments(eeg_segment_data,matched_segments,edf_input,resampling_names,true,sampling);
ids = matched_segments.segment_index.';
figure_cleanup{end+1} = save_and_track_alignment_figure( ...
    reshape([resampling_figure_handles.trace(:).';resampling_figure_handles.spectrum(:).'],[],1), ...
    clinical_directory,subject_code,6,reshape([compose("seg%02d_1_trace",ids); ...
    compose("seg%02d_2_spectrum",ids)],[],1));

% Remeasure the delivered signals using the same windows and frozen votes.
% Filtering and edge masks stay local. The acceptance criteria apply once.
remeasured = cell(n_segments,1);
moments = cell(n_segments,1);
zone_failure = [];
for s = 1:n_segments
    valid_range = valid_ranges(s,:);
    save([report_base{s} '.mat'],'valid_range','-append')
    delivered.data = resampled_eeg_segment_data{s};
    delivered.labels = resampling_names;
    delivered.valid_range = valid_range;
    filter_delivered = @(w) filter_eog_polarity(filter_ecg_polarity(w,polarities(s)), ...
        clock.eog_polarity(s,:));
    after = measure_physiology_lags(matched_segments(s,:),[],edf_input,header_all, ...
        signalHeader_all,signalCell_all,{},delivered,usable_intervals(s,:));
    if ~isempty(pool_pairs)
        [~,~,w] = measure_physiology_lags(matched_segments(s,:),[],edf_input,header_all, ...
            signalHeader_all,signalCell_all,{},delivered,usable_intervals(s,:),[],struct('pairs',pool_pairs,'extended',extended_pool));
        moments{s} = pool_windows(w,measurements{s},polarities(s),extended_pool);
    end
    % Retained proposals have no applied zone. Recheck short-window support
    % for gaps and disputed secondary signals before discarding Lm-Rm.
    for k = 1:numel(probes)
        probe = probes{k};
        if probe.candidate.segment~=s || probe.status~="retained" || ...
                all(arrayfun(@(q) isempty(q.gap) && isempty(q.secondary),probe.retention))
            continue
        end
        for width = [10 20]
            fine = measure_physiology_lags(matched_segments(s,:),[],edf_input,header_all, ...
                signalHeader_all,signalCell_all,{},delivered,probe.interval_sec,width);
            probes{k}.("after"+width) = filter_delivered(fine);
        end
    end
    if ~isempty(terminal) && terminal.segment==s
        fine = measure_physiology_lags(matched_segments(s,:),[],edf_input,header_all, ...
            signalHeader_all,signalCell_all,{},delivered,terminal.interval_sec,terminal.width_sec);
        terminal.delivered = filter_delivered(fine);
        [terminal.verification,zone_issue,terminal.confirmed] = verify_terminal_drift( ...
            terminal.before,terminal.delivered,terminal.edges,terminal.width_sec, ...
            terminal.pair,terminal.witnesses,terminal.validation);
        fprintf('  Terminal drift delivery, segment %d.\n',s)
        disp(terminal.verification,false)
        writetable(terminal.verification,[recording_base '_terminal_delivery.csv'])
        h = plot_terminal_drift(terminal,zone_issue);
        figure_cleanup{end+1} = save_and_track_alignment_figure(h,clinical_directory, ...
            subject_code,6,'terminal_drift_delivery');
        if isempty(zone_failure), zone_failure = zone_issue; end
    end
    for j = 1:numel(recording_fit.zone_probes)
        k = recording_fit.zone_probes(j);
        probe = probes{k};
        if probe.candidate.segment~=s, continue, end
        idx = recording_fit.fast_zone_indices(j);
        zone = recording_fit.zones(idx,:)-[clock.start_sec(s) clock.start_sec(s) 0];
        if probe.width_sec<1
            fine = measure_qrs_delays(matched_segments(s,:),[],edf_input,header_all, ...
                signalHeader_all,signalCell_all,{},delivered,probe.interval_sec,0,polarities(s));
        else
            fine = measure_physiology_lags(matched_segments(s,:),[],edf_input,header_all, ...
                signalHeader_all,signalCell_all,{},delivered,probe.interval_sec,probe.width_sec);
            fine = filter_delivered(fine);
            fine = fine(fine.pair==probe.pair,:);
        end
        probe.position_bias_sec = ecg_drift_bias(recording_fit,k);
        probes{k}.position_bias_sec = probe.position_bias_sec;
        if isfield(probe,'edge')
            [summary,issue,local_confirmed] = verify_boundary_drift(probe,fine,zone,correction(s));
        else
            [summary,issue,local_confirmed] = verify_drift_zone(probe.before,fine,zone, ...
                probe.width_sec,false,0,probe.position_bias_sec);
        end
        probes{k}.delivered = fine;
        probes{k}.confirmed = local_confirmed;
        probes{k}.verification = summary;
        fprintf('  EDF zone %d, applied change %+.2f ms, segment %d.\n',k,zone(3)*1000,s)
        disp(summary)
        writetable(summary,sprintf('%s_zone%02d_delivery.csv',recording_base,k))
        h = plot_drift_zone(probes{k},correction(s),issue,measurements{s},channel_mapping,probes);
        figure_cleanup{end+1} = save_and_track_alignment_figure(h,clinical_directory, ...
            subject_code,6,sprintf('drift_zone%02d_delivery',k));
        if isempty(zone_failure), zone_failure = issue; end
    end
    clear delivered
    remeasured{s} = filter_delivered(after);
    writetable(remeasured{s},[report_base{s} '_delivered.csv'])
    if include_cardiac
        resampled_eeg_segment_data{s}(end,:) = [];
    end
end
after = recording_physiology_windows(remeasured,matched_segments,trigger_Fs,usable_intervals);
[delivery,confirmed,failure] = verify_physiology_alignment(pooled,after,recording_fit, ...
    clock.duration_sec,[],clock.usable_sec);
if isfield(delivery,'secondary_ecg')
    writetable(delivery.secondary_ecg,[recording_base '_delivered_secondary_ecg.csv'])
    delivery.ecg_bias_summary = ecg_bias_summary(recording_fit,delivery.secondary_ecg);
elseif isfield(delivery,'ecg_diagnostic')
    writetable(delivery.ecg_diagnostic,[recording_base '_delivered_ecg_diagnostic.csv'])
    delivery.ecg_bias_summary = ecg_bias_summary(recording_fit,delivery.ecg_diagnostic);
end
if isfield(delivery,'ecg_bias_summary')
    report_ecg_bias([recording_fit.ecg_bias_summary;delivery.ecg_bias_summary],recording_base)
end
if isfield(recording_fit,'ecg_position') && recording_fit.ecg_position.active
    score = confirmed(confirmed.pair=="ECG" & confirmed.status=="accepted", ...
        {'segment','time_sec','pair','delay_sec'});
    score.expected_sec = expected_ecg_bias(recording_fit,score);
    score.error_sec = score.delay_sec-score.expected_sec;
    writetable(score,[recording_base '_delivered_ecg_position.csv'])
end
writetable(delivery.corroboration,[recording_base '_delivered_corroboration.csv'])
disp(delivery.corroboration,false)
if ~isempty(pool_pairs)
    [delivery.pool,issue] = pool_physiology_evidence( ...
        recording_physiology_windows(moments,matched_segments,trigger_Fs,usable_intervals), ...
        recording_fit,edf_Fs,recording_fit.pool);
    clear moments w
    report_pool(delivery.pool,[recording_base '_delivered_pool.csv'])
    if isempty(failure), failure = issue; end
end
if isempty(failure), failure = zone_failure; end
[delivery.sustained,issue] = verify_sustained_drift(pooled,confirmed,recording_fit);
if ~isempty(delivery.sustained)
    writetable(delivery.sustained,[recording_base '_sustained_delivery.csv'])
    disp(delivery.sustained,false)
end
if isempty(failure), failure = issue; end
[probes,retention_failure] = verify_retained_drift(probes,pooled,recording_fit,confirmed);
if isempty(failure), failure = retention_failure; end
[delivered_restarts,restart_failure] = verify_edf_restarts(pooled,recording_fit,confirmed);
if ~isempty(delivered_restarts)
    disp(delivered_restarts,false)
    writetable(delivered_restarts,[recording_base '_delivered_restarts.csv'])
end
if isempty(failure), failure = restart_failure; end
if isempty(failure) && ~isempty(wide)
    failure = verify_wide_search(pooled,recording_fit,clock.wide_candidate,confirmed);
end
if ~isempty(auxiliary)
    [delivered_auxiliary,issue] = verify_auxiliary_continuity(pooled,recording_fit,clock.auxiliary,confirmed);
    if isempty(failure), failure = issue; end
    disp(delivered_auxiliary,false)
    writetable(delivered_auxiliary,[recording_base '_delivered_auxiliary.csv'])
    save([recording_base '_auxiliary.mat'],'auxiliary_checks','delivered_auxiliary','-append')
    figure_cleanup = [figure_cleanup save_auxiliary_plots(auxiliary,delivered_auxiliary, ...
        pooled,recording_fit,confirmed,clinical_directory,subject_code)];
end
prior = struct('windows',pooled,'checks',ecg_checks,'corroboration',delivery.corroboration);
[delivered_regions,regional_failure,delivered_ecg_checks] = ...
    physiology_region_checks(confirmed,recording_fit,n_segments,true,prior);
if ~isempty(delivered_ecg_checks)
    writetable(delivered_ecg_checks,[recording_base '_delivered_ecg_checks.csv'])
end
if isempty(failure)
    failure = regional_failure;
end
if trigger_mode == "leading"
    % Leading alignment has exactly one segment. Its elapsed EDF times
    % are already local, and the expected delay after resampling is zero.
    zero = struct('offset_sec',0,'drift_sec_per_sec',0);
    [projected_checks,projected_failure] = detect_physiology_interruptions( ...
        confirmed,matched_segments,eeg_input,clock.usable_sec,zero);
    writetable(projected_checks,[recording_base '_delivered_interruptions.csv'])
    if ~isempty(projected_failure)
        failure = projected_failure;
    end
end
writetable(confirmed,[recording_base '_delivered.csv'])
writetable(delivered_regions,[recording_base '_delivered_regions.csv'])
disp(delivered_regions(delivered_regions.pair == recording_fit.reference | ...
    delivered_regions.status == "review" | delivered_regions.is_failure,:),false)
local = delivered_regions(delivered_regions.kind == "segment" & ...
    delivered_regions.pair == recording_fit.reference,:);
range_report.confirmed_windows = local.n;
if isempty(failure)
    range_report.recording_timing(:) = "verified";
else
    range_report.recording_timing(:) = "rejected";
    range_report.timing_error(:) = string(failure.identifier);
end
range_report.physiology_status = local.status;
range_report.physiology_status(local.n == 0) = "projected";
for s = 1:n_segments
    physiology_status = range_report.physiology_status(s);
    segment_delivery = local(s,:);
    fprintf('Segment %d, %d confirmed %s windows. Timing status: %s.\n', ...
        s,local.n(s),recording_fit.reference,physiology_status)
    save([report_base{s} '.mat'],'segment_delivery','physiology_status','-append')
end
writetable(range_report,range_file)
save([recording_base '.mat'],'delivery','delivered_regions','delivered_restarts','failure','probes','terminal', ...
    'delivered_ecg_checks','-append')
h = plot_recording_physiology(pooled,recording_fit,range_report,confirmed,failure,delivered_ecg_checks);
figure_cleanup{end+1} = save_and_track_alignment_figure(h,clinical_directory, ...
    subject_code,4,'5_recording_physiology');
if ~isempty(failure)
    throw(failure)
end
mark_step_done(6);

%% Concatenate matched segments with zero padding to the same length as the entire EDF length
[aligned_eeg_data,matched_edf_sample_mask] = concatenate_eeg_segments( ...
    resampled_eeg_segment_data,matched_segments,edf_input,aligned_eeg_channel_names,valid_ranges, ...
    restarts);
[usable_edf_sample_mask,sample_bounds] = usable_edf_mask( ...
    matched_edf_sample_mask,matched_segments,edf_input,usable_intervals);
range_report.first_usable_edf_sample = sample_bounds(:,1);
range_report.last_usable_edf_sample = sample_bounds(:,2);
writetable(range_report,range_file)
mark_step_done(7);

%% Insert the concatenated EEG channel data into EDF file
% Detect whether clinical M1/M2 are faulty and prepare 12 output channels without changing headers.
[signalCell_final, sanity_figure_handle] = substitute_eeg_data( ...
    aligned_eeg_data, aligned_eeg_channel_names, edf_eeg_channel_names, ...
    signalHeader_all, signalCell_all, matched_edf_sample_mask, true, usable_edf_sample_mask);
figure_cleanup{end + 1} = save_and_track_alignment_figure(sanity_figure_handle, clinical_directory, subject_code, 8, 'scalp_substitution');
mark_step_done(8);

%% Final sanity check plots
% 9.1) Compare mapped native C3:M2 with C3:M2 reconstructed from final output EDF signals
sanity_figure_handle = sanity_check_spectrogram(EEG, header_all, signalHeader_all, signalCell_final, channel_overrides);
figure_cleanup{end + 1} = save_and_track_alignment_figure(sanity_figure_handle, clinical_directory, subject_code, 9, '1_spectrogram');

% 9.2) Compare aligned HD-EEG VEOGL with original clinical EOG signals
sanity_figure_handle = sanity_check_eog(aligned_eeg_data, aligned_eeg_channel_names, signalHeader_all, signalCell_all, edf_Fs, channel_overrides);
figure_cleanup{end + 1} = save_and_track_alignment_figure(sanity_figure_handle, clinical_directory, subject_code, 9, '2_eog');
mark_step_done(9);

%% Save aligned EDF file
% Finish and verify all reports before replacing an existing EDF.
publish_diagnostics('complete')
edfFN = strrep(fn_edf, '.edf', '_aligned.edf');
blockEdfWrite(edfFN, header_all, signalHeader_all, signalCell_final);
mark_step_done(10);

fprintf('\nAlignment complete.\n')

% An uncaptured output would otherwise persist in ans and keep figures open.
if nargout == 0
    figure_cleanup = {};
end

end

function cleanup = save_auxiliary_plots(auxiliary,report,windows,fit,confirmed,directory,subject)
cleanup = cell(1,height(report));
for j=1:height(report)
    row = [report(j,:) auxiliary(j,{'pulse_sec','pulse_error_sec'})];
    h = plot_auxiliary_alignment(row,windows,fit,confirmed);
    cleanup{j} = save_and_track_alignment_figure(h,directory,subject,4,sprintf('3_auxiliary%02d',j));
end
end

function report_ecg_bias(rows,base)
writetable(rows,[base '_ecg_bias_summary.csv'])
r = rows(end,:);
role = "ECG bias diagnostic only";
if r.validation, role = "WARNING: Secondary ECG validation used held-out predictions"; end
fprintf('  %s (%s, %s). Predictions for %d/%d windows. Raw and scored ECG p95 %.2f and %.2f ms.\n', ...
    role,r.method,r.stage,r.predicted,r.windows,r.raw_p95_ms,r.scored_p95_ms)
fprintf('  ECG minus scalp median absolute difference %.2f and %.2f ms across %d paired windows.\n', ...
    r.raw_paired_median_abs_ms,r.scored_paired_median_abs_ms,r.shared)
if isfinite(r.scored_max_difference_ms)
    fprintf('  Raw and scored maximum model difference %.2f and %.2f ms, drift difference %+.2f and %+.2f ms.\n', ...
        r.raw_max_difference_ms,r.scored_max_difference_ms,r.raw_drift_difference_ms,r.scored_drift_difference_ms)
end
end

function [probes,terminal,failure] = scan_drift_probes(probes,terminal,occupied,pooled,clock, ...
        trigger_mode,measurements,usable_intervals,matched_segments,eeg_input,edf_input, ...
        header_all,signalHeader_all,signalCell_all,channel_overrides)
failure = [];
polarities = clock.ecg_polarity;
n_segments = height(matched_segments);
screen = pooled;
if ~isempty(occupied)
    % Mask accepted intervals in the local search only. Inside each
    % remaining piece their contribution is constant, so fine probes can
    % measure the native delays directly and retain absolute predictions.
    previous = struct('offset_sec',0,'drift_sec_per_sec',0,'zones',occupied);
    screen.delay_sec = screen.delay_sec-physiology_delay(previous,screen.time_sec);
    cuts = array2table(occupied(:,1:2),'VariableNames',{'flat_start_sec','flat_end_sec'});
    if ~isempty(clock.restarts)
        cuts = [cuts;clock.restarts(:,cuts.Properties.VariableNames)];
    end
    clock.restarts = cuts;
end
if trigger_mode=="continuous" && isempty(terminal) && clock.usable_sec(2)==clock.duration_sec && ...
        ~any(occupied(:,2)==clock.duration_sec)
    s = n_segments;
    limits = clinical_interval(usable_intervals(s,:),clock,s,clock.duration_sec);
    proposal = detect_terminal_drift(measurements{s},limits,polarities(s));
    if ~isempty(proposal)
        fprintf('  Testing sustained %s drift through recording end near %.2f min in segment %d.\n', ...
            proposal.pair,proposal.clock.zones(1)/60,s)
        measure = @(width) filter_eog_polarity(measure_physiology_lags(matched_segments(s,:),eeg_input, ...
            edf_input,header_all,signalHeader_all,signalCell_all,channel_overrides,[], ...
            proposal.interval_sec,width),clock.eog_polarity(s,:));
        [terminal,failure] = refine_terminal_drift(proposal,measure(10),measure(20),polarities(s));
        if ~isempty(terminal)
            terminal.segment = s;
            report_terminal(terminal)
            if isempty(failure)
                inc = struct('offset_sec',0,'drift_sec_per_sec',0,'zones',terminal.zones);
                last = screen.segment==s;
                screen.delay_sec(last) = screen.delay_sec(last)-physiology_delay(inc,screen.local_sec(last));
            end
        end
        clear measure
    end
end
% A rapid change at a true recording edge has only one ordinary flank.
% Measure a short neighborhood directly, since the regular grid can miss
% the entire change. The separate terminal fit always takes precedence.
interior = usable_intervals;
if trigger_mode=="continuous" && isempty(failure)
    if ~isempty(terminal), interior(end,2) = min(interior(end,2),terminal.edges(1)); end
    for edge = ["start" "end"]
        if edge=="start"
            if clock.usable_sec(1)~=0 || any(occupied(:,1)==0), continue, end
            s = 1;
            anchor = 0;
        else
            if ~isempty(terminal) || clock.usable_sec(2)~=clock.duration_sec || ...
                    any(occupied(:,2)==clock.duration_sec), continue, end
            s = n_segments;
            anchor = clock.duration_sec;
        end
        limits = clinical_interval(interior(s,:),clock,s,anchor);
        % The same 16 minutes with the same frozen signs give the same
        % decision. Reprobe an edge only if a new cut shortens its data.
        if diff(limits)<300 || (~isempty(occupied) && diff(limits)>=960), continue, end
        if any(cellfun(@(p) isfield(p,'edge') && p.edge==edge,probes)), continue, end
        % Use at most 16 minutes from this uninterrupted edge.
        center = limits(1)+480;
        if edge=="end", center = limits(2)-480; end
        candidate = table(s,center,edge,'VariableNames',{'segment','center_sec','edge'});
        p = refine_drift_zone(candidate,limits,polarities(s), ...
            matched_segments(s,:),eeg_input,edf_input,header_all,signalHeader_all, ...
            signalCell_all,channel_overrides,clock.eog_polarity(s,:));
        if isempty(p), continue, end
        probes{end+1} = p; %#ok<AGROW>
        z = p.fit.zone;
        fprintf('  Rapid %s drift, %s: %.2f to %.2f s, %+.2f ms (%s). %s\n', ...
            edge,p.pair,z(1),z(2),1000*z(3),p.status,p.reason)
        if p.status~="accepted", continue, end
        inc = struct('offset_sec',0,'drift_sec_per_sec',0,'zones',z);
        rows = screen.segment==s;
        screen.delay_sec(rows) = screen.delay_sec(rows)-physiology_delay(inc,screen.local_sec(rows));
        if edge=="start"
            interior(s,1) = z(2);
        else
            interior(s,2) = z(1);
        end
    end
end
candidates = detect_drift_zones(screen,polarities,clock.restarts);
% Pending disputes stay in the list for retention and delivery checks.
% Do not remeasure the very same proposal on each residual pass.
for k = 1:numel(probes)
    if ~isfield(probes{k},'contrasts'), continue, end
    prior = probes{k}.contrasts;
    for j = 1:height(prior)
        same = candidates.segment==prior.segment(j) & candidates.pair==prior.pair(j) & ...
            candidates.center_sec==clock.start_sec(prior.segment(j))+prior.center_sec(j);
        candidates(same,:) = [];
    end
end
while ~isempty(candidates) && isempty(failure)
    % Probe all modalities together for one signed change. Candidate times
    % are pooled, but signal extraction is always local to a true segment.
    s = candidates.segment(1);
    % Do not merge candidate groups or remeasure across a clinical outage.
    limits = clinical_interval(interior(s,:),clock,s,candidates.center_sec(1));
    if candidates.center_sec(1)<clock.start_sec(s)+limits(1) || ...
            candidates.center_sec(1)>=clock.start_sec(s)+limits(2)
        failure = MException('fit_physiology_alignment:UnresolvedChange', ...
            'Additional timing contrast inside a corrected boundary at %.2f s.',candidates.center_sec(1));
        break
    end
    same = candidates.segment==s & candidates.center_sec-candidates.center_sec(1)<=300 & ...
        sign(candidates.contrast_sec)==sign(candidates.contrast_sec(1)) & ...
        candidates.center_sec<=clock.start_sec(s)+limits(2);
    group = candidates(same,:);
    candidates(same,:) = [];
    [~,best] = max(abs(group.contrast_sec));
    candidate = group(best,:);
    if ~isempty(occupied)
        % Restore the native ECG lag hint used to seed beat refinement.
        candidate.lag_sec = candidate.lag_sec+physiology_delay(previous,candidate.center_sec);
    end
    candidate.center_sec = candidate.center_sec-clock.start_sec(s);
    fprintf('  Refining %s contrast %+.2f ms near EDF %.2f min in segment %d.\n', ...
        candidate.pair,1000*candidate.contrast_sec,group.center_sec(best)/60,s)
    probe = refine_drift_zone(candidate,limits,polarities(s), ...
        matched_segments(s,:),eeg_input,edf_input,header_all,signalHeader_all, ...
        signalCell_all,channel_overrides,clock.eog_polarity(s,:));
    probe.clinical_interval_sec = limits;
    % If this group needs the common-clock fallback, check every proposing
    % signal at its own center, including proposals merged during refinement.
    group.center_sec = group.center_sec-clock.start_sec(s);
    probe.contrasts = group;
    probes{end+1} = probe; %#ok<AGROW>
    fprintf('  %s (%s), %.2f s observations. %s\n',probe.pair,probe.status, ...
        probe.width_sec,probe.reason)
    turns = probe.context.transitions;
    for j = 1:height(turns)
        fprintf('  Position %g to %g at segment %.2f min.', ...
            turns.from_code(j),turns.to_code(j),turns.time_sec(j)/60)
        if abs(turns.time_sec(j)-candidate.center_sec)<=180
            fprintf(' QRS templates (%d/%d beats)',turns.n_before(j),turns.n_after(j))
            if isfinite(turns.edf_r(j)) && isfinite(turns.hd_r(j))
                fprintf(' EDF r=%.3f, HD r=%.3f.',turns.edf_r(j),turns.hd_r(j))
            else
                fprintf(' unavailable.')
            end
            if turns.advisory(j)
                fprintf(' WARNING: QRS shape changed near a position change. Advisory only.')
            end
        end
        fprintf('\n')
    end
    rates = probe.fit.rates;
    if ~isempty(rates)
        fprintf('  Extra rates (ppm) [%+.1f %+.1f %+.1f %+.1f %+.1f], %s.\n', ...
            rates.ppm,rates.status)
    end
    if probe.status=="accepted"
        if isempty(probe.corroborating_pairs)
            fprintf('  Only %s resolves this rate change.\n',probe.pair)
        else
            fprintf('  Corroborated by %s.\n',strjoin(probe.corroborating_pairs,', '))
        end
        z = probe.fit.zone;
        fprintf(['  Local zone %.2f to %.2f s, extra %+.2f ms. Prediction spread %.2f ms. ' ...
            'Held-out MAE (ramp, step, line) %.2f, %.2f, %.2f ms.\n'], ...
            z(1),z(2),1000*z(3),1000*probe.fit.spread_sec,1000*probe.fit.cv_mae_sec)
    end
end
end

function report_terminal(p)
fprintf(['  Terminal %s, segment %d, %.0f s windows. Initial p95 %.2f ms, ' ...
    'spread %.2f ms. %s.\n'],p.pair,p.segment,p.width_sec, ...
    1000*p.initial.p95_sec,1000*p.initial.spread_sec,p.initial.reason)
if ~isempty(p.secondary)
    r = p.secondary;
    fprintf(['  Secondary drift %.2f to %.2f min, %+.2f ms. Held-out p95 %.2f ms, ' ...
        'spread %.2f ms, largest slope deviation %.1f%% across %d blocks. %s.\n'], ...
        r.zone(1:2)/60,1000*r.zone(3),1000*r.p95_sec,1000*r.spread_sec, ...
        100*r.slope_deviation,r.n_blocks,r.reason)
    for j = 1:numel(p.witnesses)
        w = p.witnesses(j);
        fprintf('    Corroborating %s, change %+.2f ms, fixed bias %+.2f ms.\n', ...
            w.pair,w.fit.zone(3)*1000,w.bias_sec*1000)
    end
end
fprintf('  First level %.2f to %.2f min, held-out p95 %.2f ms, spread %.2f ms. %s.\n', ...
    p.edges([1 end])/60,1000*p.first.p95_sec,1000*p.first.spread_sec,p.first.reason)
end

function [measurements,qualities,polarities,pooled,clock] = measure_segments( ...
        segments,eeg,edf,header,signal_headers,signals,overrides,usable)
n = height(segments);
measurements = cell(n,1);
qualities = cell(n,1);
polarities = zeros(n,1);
eog_polarities = zeros(n,2);
for s = 1:n
    [w,qualities{s}] = measure_physiology_lags(segments(s,:),eeg,edf, ...
        header,signal_headers,signals,overrides,[],usable(s,:));
    [w,polarities(s)] = filter_ecg_polarity(w);
    [measurements{s},eog_polarities(s,:)] = filter_eog_polarity(w);
end
[pooled,clock] = recording_physiology_windows(measurements,segments,edf.trigger_Fs,usable);
clock.ecg_polarity = polarities;
clock.eog_polarity = eog_polarities;
end

function [q,failure] = check_recording_clock(fit,clock,intervals,pooled,segments,measurements,eeg,terminal)
% Evaluate diagnostics on the recentered clock. Pooling and resampling
% both read HD with the full restart step exactly once.
q.correction = segment_physiology_timing(fit,clock,intervals);
q.sampling = q.correction;
if isfield(clock,'wide_candidate')
    lookup = fit;
    lookup.restarts.shift_sec = lookup.restarts.total_shift_sec;
    q.sampling = segment_physiology_timing(lookup,clock,intervals);
end
[q.regions,failure,q.ecg_checks] = physiology_region_checks(pooled,fit,height(segments));
if isempty(failure) && isfield(clock,'wide_candidate')
    failure = verify_wide_search(pooled,fit,clock.wide_candidate);
end
if isempty(failure) && ~isempty(terminal)
    predicted = terminal.before;
    predicted.delay_sec = predicted.delay_sec-physiology_delay(q.correction(end),predicted.time_sec);
    [terminal.validation,failure] = verify_terminal_drift(terminal.before,predicted, ...
        terminal.edges,terminal.width_sec,terminal.pair,terminal.witnesses,[],ecg_drift_bias(fit,0));
end
q.terminal = terminal;
if isfield(clock,'auxiliary')
    [q.auxiliary,issue] = verify_auxiliary_continuity(pooled,fit,clock.auxiliary);
    if isempty(failure), failure = issue; end
end
for s = 1:height(segments)
    [q.interruptions{s},issue] = detect_physiology_interruptions( ...
        measurements{s},segments(s,:),eeg,intervals(s,:),q.correction(s));
    if ~isempty(issue), failure = issue; end
end
end

function sampling = secondary_sampling(fit,clock,usable)
% Waveform reads need the full advance. The ECG delays and diagnostic
% model are already relative to the recentered search.
if isfield(clock,'wide_candidate')
    fit.restarts.shift_sec = fit.restarts.shift_sec+fit.restarts.coarse_sec;
end
sampling = segment_physiology_timing(fit,clock,usable);
end

function all = collect_moments(pairs,sampling,extended,fragments,segments,eeg,edf,h,sh,signals,overrides,usable,raw,polarity)
moments = cell(height(segments),1);
for s = 1:height(segments)
    opts = struct('pairs',pairs,'timing',sampling(s),'extended',extended,'position_fragments',fragments);
    [~,~,w] = measure_physiology_lags(segments(s,:),eeg,edf,h,sh,signals, ...
        overrides,[],usable(s,:),[],opts);
    moments{s} = pool_windows(w,raw{s},polarity(s),extended);
end
all = recording_physiology_windows(moments,segments,edf.trigger_Fs,usable);
end

function w = pool_windows(w,original,polarity,extended)
% Admit weak and ambiguous individual peaks without reviving invalid data.
w.polarity = repmat(polarity,height(w),1);
for pair = unique(w.pair).'
    rows = w.pair==pair;
    status = original.status(original.pair==pair);
    valid = ~ismember(status,["bad signal","flat difference","unavailable","edge","polarity mismatch"]);
    if ismember('fragment_n',w.Properties.VariableNames)
        fraction = original.retained_fraction(original.pair==pair);
        short = status=="bad signal" & fraction>=.05 & fraction<.5;
        w.fragment_n(rows) = w.fragment_n(rows).*short;
    end
    if extended && pair~="ECG"
        % The waveform pass still rejects every other quality failure.
        fraction = original.retained_fraction(original.pair==pair);
        valid = valid | (status=="bad signal" & fraction>=.25 & fraction<.5);
    end
    if pair=="ECG" && polarity==0, valid(:) = false; end
    w.n(rows) = w.n(rows).*valid;
end
end

function report_pool(result,path)
if isempty(result.blocks)
    fprintf('  No usable pooled waveform blocks.\n')
    return
end
writetable(result.blocks,path)
for pair = unique(result.blocks.pair).'
    b = result.blocks(result.blocks.pair==pair,:);
    chosen = b(b.selected,:);
    if ~isempty(chosen)
        fprintf(['  Pooled %s support at level %s, %d blocks, %.1f min retained. ' ...
            'Residuals %+.2f to %+.2f ms.\n'],pair,chosen.level(1),height(chosen), ...
            sum(chosen.retained_sec)/60,min(chosen.delay_ms),max(chosen.delay_ms))
    else
        fprintf('  Pooled %s inconclusive.\n',pair)
    end
    if any(b.status=="conflict")
        disp(b(b.status=="conflict",:),false)
    end
end
end

function report_refit_pool(comparison,path)
if ~isempty(comparison), writetable(comparison,path), end
if isempty(comparison) || ~any(comparison.selected)
    fprintf('  ECG refit comparison unavailable. No selected scalp blocks.\n')
    return
end
% Only summarize the selected scale so no window is counted twice.
chosen = comparison(comparison.selected,:);
for pair = unique(chosen.pair).'
    rows = chosen.pair==pair;
    paired = chosen(rows & chosen.comparison=="paired",:);
    fprintf('  ECG refit, pooled %s, %d/%d selected blocks comparable.',pair,height(paired),nnz(rows))
    if ~isempty(paired)
        fprintf([' Median absolute residual %.2f ms before, %.2f ms after.' ...
            ' Median paired reduction %+.2f ms.'],median(abs(paired.before_ms)), ...
            median(abs(paired.after_ms)),median(paired.abs_gain_ms))
    end
    fprintf('\n')
end
end

function limits = clinical_interval(limits,clock,s,center)
% CENTER uses the recording clock. The returned limits are segment-local.
start = clock.start_sec(s);
for j = 1:height(clock.restarts)
    r = clock.restarts(j,:);
    if center>=r.flat_end_sec
        limits(1) = max(limits(1),r.flat_end_sec-start);
    elseif center<r.flat_start_sec
        limits(2) = min(limits(2),r.flat_start_sec-start);
    else
        error('align_recordings:InvalidDriftCandidate', ...
            'A drift candidate at %.3f s lies inside a clinical outage.',center)
    end
end
end
