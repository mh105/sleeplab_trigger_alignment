function [ figure_cleanup ] = align_recordings(subject_code, trig_channel, channel_overrides, usable_range)
%% Sleep and EEG Recording Alignment with Stochastic (all night) Triggers
% Use align_recordings('sas_058', 'auto') to find and scale the EDF trigger.
% Optional channel overrides: align_recordings('sas_046', 'TcPPG', {'C3', 'LL5'})
% Fourth argument: 'auto' (default), 'full', or [start end] seconds per
% matched segment. Only persistent terminal HD failure shortens auto checks.
% Select continuous or leading trigger alignment from observed coverage.
% Always apply and verify the physiological correction. Leading alignment
% requires full-range checks because the trigger clock is extrapolated.
% The EDF timeline is retained even when auto shortens checks for a
% continuous segment. Exclude any unvalidated tail from analysis.

if nargin < 2 || isempty(trig_channel)
    trig_channel = 'TcPPG';
end
if nargin < 3
    channel_overrides = {};
end
if nargin < 4
    usable_range = 'auto';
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
    'Trigger clock and physiological timing validated'; ...
    'HD-EEG channels truncated'; ...
    'HD-EEG channels resampled'; ...
    'Aligned segments concatenated and padded'; ...
    'Final output EDF channels prepared'; ...
    'Final sanity checks completed'; ...
    'Aligned EDF saved'};
progress_step_count = numel(progress_steps);
mark_step_done = @(step_i) fprintf('  [%s%s] %2d/%d  [done] %s\n', repmat('=', 1, step_i), repmat('-', 1, progress_step_count - step_i), step_i, progress_step_count, progress_steps{step_i});

fprintf('\nAlignment checklist\n')
fprintf('Physiological correction and verification required.\n')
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

% Choose the check interval independently of the physiological fit. Keep
% the full trigger table for both clock transformations and for output.
usable_intervals = [zeros(height(matched_segments),1),matched_segments.edf_duration_sec];
if range_mode == "auto"
    [usable_intervals, evidence] = detect_usable_range(matched_segments,eeg_input,channel_mapping);
    if isempty(evidence)
        fprintf('AUTO usable range unchanged. Checking all matched segments in full.\n')
    else
        s = height(matched_segments);
        fprintf(['\n*** AUTO USABLE RANGE SHORTENED in segment %d ***\n' ...
            'At least %d HD sources abnormal continuously from %.2f min through the end of the recording.\n' ...
            'Usable range for physiology and voltage checks: first %.2f of %.2f minutes in this segment.\n' ...
            'An exported EDF retains the unvalidated tail. Exclude it from analysis.\n\n'], ...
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
range_file = fullfile(clinical_directory,[subject_code '_usable_range_' execution_datetime '.csv']);
writetable(range_report,range_file)
fprintf('Usable ranges from each first matched trigger saved to %s\n',range_file)
disp(range_report,false)
if trigger_mode == "leading" && ~isequal(usable_intervals,[0 matched_segments.edf_duration_sec])
    error('align_recordings:IncompleteLeadingRange', ...
        ['Leading alignment requires physiology throughout the projected interval. ' ...
         'A shortened usable range cannot validate that projection.'])
end

% 4.4-4.5) Measure residual delay on the fitted trigger clock before
% substitution. Produce diagnostics for every segment even if one fails.
assessment = cell(height(matched_segments),1);
timing_figures = cell(1,height(matched_segments));
measurements = cell(size(assessment));
report_base = cell(size(assessment));
first_failure = [];
for s = 1:height(matched_segments)
    segment = matched_segments(s,:);
    usable_sec = usable_intervals(s,:);
    trigger_residuals = segment_residuals{s};
    [measurements{s}, channel_quality] = measure_physiology_lags( ...
        segment, eeg_input, edf_input, header_all, signalHeader_all, ...
        signalCell_all, channel_overrides, [], usable_sec);
    % Select once per segment, before the interruption scan and the fit.
    % The original peaks and delays remain available in the diagnostic CSV.
    [measurements{s},ecg_polarity] = filter_ecg_polarity(measurements{s});
    ecg = measurements{s}(measurements{s}.pair == "ECG",:);
    fprintf(['Segment %d ECG polarity %+.0f (0 = undecided). ' ...
        '%d accepted, %d opposite-polarity windows excluded.\n'], ...
        s,ecg_polarity,nnz(ecg.status == "accepted"),nnz(ecg.status == "polarity mismatch"))
    report_base{s} = fullfile(clinical_directory, sprintf( ...
        '%s_physiology_%s_seg%02d',subject_code,execution_datetime,s));
    writetable(measurements{s},[report_base{s} '.csv'])
    writetable(channel_quality,[report_base{s} '_channels.csv'])
    writetable(trigger_residuals,[report_base{s} '_triggers.csv'])
    fprintf('Segment %d physiology measurements saved to %s.csv\n',s,report_base{s})
    if ~isempty(channel_quality)
        fprintf('Segment %d channel checks before cross-correlation (window counts)\n',s)
        disp(groupsummary(channel_quality,{'pair','system','channel','status'}),false)
    end
    timing = [];
    rejection = '';
    % Scan retained lag estimates first. A single global slope can absorb a
    % timing step, especially when windows are missing around the break.
    [interruptions,failure] = detect_physiology_interruptions( ...
        measurements{s},segment,eeg_input,usable_sec);
    writetable(interruptions,[report_base{s} '_interruptions.csv'])
    if isempty(failure)
        try
            timing = fit_physiology_alignment(measurements{s},segment.edf_duration_sec,s,usable_sec);
            timing.ecg_polarity = ecg_polarity;
        catch exception
            if ~startsWith(exception.identifier,'fit_physiology_alignment:')
                rethrow(exception)
            end
            failure = exception;
        end
    end
    if ~isempty(failure)
        rejection = failure.message;
        fprintf('\nRejected segment %d: %s\n',s,rejection)
        if isempty(first_failure)
            first_failure = failure;
        end
    end
    if ~isempty(timing) && trigger_mode == "leading"
        fprintf(['Projected trigger clock relative to clinical time: %+.3f ppm ' ...
            '(%+.2f ms/hour), assuming the opening slope persists.\n'], ...
            timing.drift_sec_per_sec*1e6,timing.drift_sec_per_sec*3.6e6)
    end
    assessment{s} = timing;
    save([report_base{s} '.mat'],'segment','timing','rejection','trigger_residuals', ...
        'channel_mapping','channel_quality','trigger_Fs','edf_Fs','trigger_mode','interruptions', ...
        'range_mode','usable_sec','ecg_polarity')
    h = plot_physiology_alignment(measurements{s},timing,segment.edf_duration_sec, ...
        s,trigger_residuals,usable_sec,interruptions);
    timing_figures{s} = save_and_track_alignment_figure(h, ...
        clinical_directory,subject_code,4,sprintf('4_seg%02d_physiology',s));
end
if ~isempty(first_failure)
    % Detector failures are constructed before saving the evidence.
    throw(first_failure)
end
figure_cleanup = [figure_cleanup timing_figures];
mark_step_done(4);

%% Truncate relevant HD-EEG channels to within segment sample bounds
% Keep native HD cardiac activity through the same resampling pass when
% it supported an estimate. It is never substituted into the EDF.
include_cardiac = any(cellfun(@(fit) any(fit.support == "ECG"),assessment));
[eeg_segment_data, resampling_names] = truncate_eeg_segments(matched_segments, ...
    eeg_input, aligned_eeg_channel_names, channel_overrides, include_cardiac);
mark_step_done(5);

%% Resample HD-EEG signal into EDF sampling rate
% Compose each fitted trigger clock with any physiological timing adjustment.
[resampled_eeg_segment_data, resampling_figure_handles, valid_ranges] = ...
    resample_eeg_segments(eeg_segment_data, matched_segments, edf_input, ...
    resampling_names, true, vertcat(assessment{:}));
figure_cleanup{end + 1} = save_and_track_alignment_figure(reshape([resampling_figure_handles.trace(:).'; resampling_figure_handles.spectrum(:).'], [], 1), clinical_directory, subject_code, 6, reshape([compose("seg%02d_1_trace", 1:height(matched_segments)); compose("seg%02d_2_spectrum", 1:height(matched_segments))], [], 1));
% Verify the actual delivered samples while the channels are still separate.
% Write evidence before the final gate so a failed check remains inspectable.
for s = 1:height(matched_segments)
    segment = matched_segments(s,:);
    usable_sec = usable_intervals(s,:);
    valid_range = valid_ranges(s,:);
    delivered.data = resampled_eeg_segment_data{s};
    delivered.labels = resampling_names;
    delivered.valid_range = valid_range;
    after = measure_physiology_lags(segment, [], edf_input, header_all, ...
        signalHeader_all, signalCell_all, {}, delivered, usable_sec);
    after = filter_ecg_polarity(after,assessment{s}.ecg_polarity);
    clear delivered
    writetable(after,[report_base{s} '_delivered.csv'])
    save([report_base{s} '.mat'],'valid_range','-append')
    delivery = verify_physiology_alignment(measurements{s},after, ...
        assessment{s},segment.edf_duration_sec,s,usable_sec);
    save([report_base{s} '.mat'],'delivery','-append')
    if include_cardiac
        resampled_eeg_segment_data{s}(end,:) = [];
    end
end
mark_step_done(6);

%% Concatenate matched segments with zero padding to the same length as the entire EDF length
% Keep the supported sample mask distinct from the selected QA interval.
[aligned_eeg_data, matched_edf_sample_mask] = concatenate_eeg_segments( ...
    resampled_eeg_segment_data, matched_segments, edf_input, ...
    aligned_eeg_channel_names, valid_ranges);
[usable_edf_sample_mask, sample_bounds] = usable_edf_mask( ...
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
edfFN = strrep(fn_edf, '.edf', '_aligned.edf');
blockEdfWrite(edfFN, header_all, signalHeader_all, signalCell_final);
mark_step_done(10);

fprintf('\nAlignment complete.\n')

% An uncaptured output would otherwise persist in ans and keep figures open.
if nargout == 0
    figure_cleanup = {};
end

end
