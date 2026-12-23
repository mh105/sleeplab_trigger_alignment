function tests = test_truncate_eeg_segments
tests = functiontests(localfunctions);
end

function setupOnce(~)
project_path = fileparts(fileparts(mfilename('fullpath')));
addpath(project_path)
addpath(fullfile(project_path, 'helper_functions'))
end

function testExtractsEverySegmentInRequestedChannelOrder(testCase)
source_channel_names = { ...
    'unused', 'RR2', 'L1', 'RD6', 'LA2', 'VEOGL', ...
    'LL11', 'R1', 'LD6', 'RA2', 'LL2', 'RR11'};
eeg_input = make_eeg_input(source_channel_names, 12);
matched_segments = table([2; 8], [5; 10], ...
    'VariableNames', {'eeg_start_sample', 'eeg_end_sample'});
aligned_channel_names = { ...
    'Fp1', 'Fp2', 'F3', 'F4', 'C3', ...
    'C4', 'O1', 'O2', 'M1', 'M2', 'VEOGL'};
expected_channel_index = [3 8 11 2 5 10 7 12 9 4 6];

eeg_segment_data = truncate_eeg_segments( ...
    matched_segments, eeg_input, aligned_channel_names);

verifySize(testCase, eeg_segment_data, [2 1])
verifyEqual(testCase, eeg_segment_data{1}, ...
    eeg_input.EEG.data(expected_channel_index, 2:5))
verifyEqual(testCase, eeg_segment_data{2}, ...
    eeg_input.EEG.data(expected_channel_index, 8:10))
verifySize(testCase, eeg_segment_data{1}, [11 4])
verifySize(testCase, eeg_segment_data{2}, [11 3])
verifyClass(testCase, eeg_segment_data{1}, 'single')
end

function testWorkingCardiacSourceDoesNotRescueFlatMappedSegment(testCase)
input = make_eeg_input({'LA2','RD6','Lm','Rm'},12);
input.EEG.data(1:2,8:12) = repmat([0;5],1,5);
segments = table([1;8],[6;12], ...
    'VariableNames',{'eeg_start_sample','eeg_end_sample'});
verifyError(testCase,@()truncate_eeg_segments(segments,input,{'C3','M2'},{},true), ...
    'truncate_eeg_segments:FlatSegment')
end

function testMissingMappedHdEegChannelFails(testCase)
source_channel_names = { ...
    'L1', 'R1', 'LA2', 'RA2', 'LD6', ...
    'RD6', 'LL11', 'RR11', 'LL2', 'VEOGL'};
eeg_input = make_eeg_input(source_channel_names, 5);
matched_segments = table(1, 5, ...
    'VariableNames', {'eeg_start_sample', 'eeg_end_sample'});
aligned_channel_names = { ...
    'Fp1', 'Fp2', 'F3', 'F4', 'C3', ...
    'C4', 'O1', 'O2', 'M1', 'M2', 'VEOGL'};

verifyError(testCase, @() truncate_eeg_segments( ...
    matched_segments, eeg_input, aligned_channel_names), ...
    'truncate_eeg_segments:MissingChannel')
end

function testReplacementWorksWithoutDefaultSource(testCase)
eeg_input = make_eeg_input({'RD6', 'LL5', 'L1'}, 8);
matched_segments = table([2; 6], [4; 8], ...
    'VariableNames', {'eeg_start_sample', 'eeg_end_sample'});

eeg_segment_data = truncate_eeg_segments( ...
    matched_segments, eeg_input, {'C3', 'Fp1', 'M2'}, {'C3', 'LL5'});

verifyEqual(testCase, eeg_segment_data{1}, ...
    eeg_input.EEG.data([2 3 1], 2:4))
verifyEqual(testCase, eeg_segment_data{2}, ...
    eeg_input.EEG.data([2 3 1], 6:8))
end

function testMultipleOverridesPreserveRequestedOrderAndOtherDefaults(testCase)
eeg_input = make_eeg_input( ...
    {'LA2', 'RD6', 'LL5', 'RD5', 'L1', 'RR5', 'RA2'}, 5);
matched_segments = table(1, 5, ...
    'VariableNames', {'eeg_start_sample', 'eeg_end_sample'});

eeg_segment_data = truncate_eeg_segments( ...
    matched_segments, eeg_input, {'M2', 'C4', 'Fp1', 'C3'}, ...
    {'C3', 'LL5'; 'M2', 'RD5'; 'C4', 'RR5'});

verifyEqual(testCase, eeg_segment_data{1}, ...
    eeg_input.EEG.data([4 6 5 3], :))
end

function testExplicitEmptyOverridesKeepDefaults(testCase)
eeg_input = make_eeg_input({'LA2', 'RD6'}, 5);
matched_segments = table(1, 5, ...
    'VariableNames', {'eeg_start_sample', 'eeg_end_sample'});

default_data = truncate_eeg_segments( ...
    matched_segments, eeg_input, {'C3', 'M2'});
empty_override_data = truncate_eeg_segments( ...
    matched_segments, eeg_input, {'C3', 'M2'}, {});

verifyEqual(testCase, empty_override_data, default_data)
end

function testMissingReplacementChannelFails(testCase)
eeg_input = make_eeg_input({'LA2'}, 5);
matched_segments = table(1, 5, ...
    'VariableNames', {'eeg_start_sample', 'eeg_end_sample'});

verifyError(testCase, @() truncate_eeg_segments( ...
    matched_segments, eeg_input, {'C3'}, {'C3', 'LL5'}), ...
    'truncate_eeg_segments:MissingChannel')
end

function testMalformedOverridesFail(testCase)
eeg_input = make_eeg_input({'LA2', 'LL5'}, 5);
matched_segments = table(1, 5, ...
    'VariableNames', {'eeg_start_sample', 'eeg_end_sample'});
invalid_overrides = { ...
    {'C3'}, {'C3', 'LL5', 'C4'}, {{'C3'}, {'LL5'}}, ...
    {'C3', 42}, {'', 'LL5'}, []};

for override_i = 1:numel(invalid_overrides)
    verifyError(testCase, @() truncate_eeg_segments( ...
        matched_segments, eeg_input, {'C3'}, ...
        invalid_overrides{override_i}), ...
        'get_hd_eeg_channel_mapping:InvalidOverrides')
end
end

function testUnknownOverrideTargetFails(testCase)
eeg_input = make_eeg_input({'LA2', 'LL5'}, 5);
matched_segments = table(1, 5, ...
    'VariableNames', {'eeg_start_sample', 'eeg_end_sample'});

verifyError(testCase, @() truncate_eeg_segments( ...
    matched_segments, eeg_input, {'C3'}, {'C33', 'LL5'}), ...
    'get_hd_eeg_channel_mapping:UnsupportedOverrideChannel')
end

function testDuplicateOverrideTargetFails(testCase)
eeg_input = make_eeg_input({'LA2', 'LL5'}, 5);
matched_segments = table(1, 5, ...
    'VariableNames', {'eeg_start_sample', 'eeg_end_sample'});

verifyError(testCase, @() truncate_eeg_segments( ...
    matched_segments, eeg_input, {'C3'}, ...
    {'C3', 'LL5'; 'C3', 'LA2'}), ...
    'get_hd_eeg_channel_mapping:DuplicateOverrideChannel')
end

function eeg_input = make_eeg_input(channel_names, n_samples)
for channel_i = numel(channel_names):-1:1
    chanlocs(channel_i).labels = channel_names{channel_i};
end
eeg_input.EEG.chanlocs = chanlocs;
eeg_input.EEG.data = single(reshape( ...
    1:(numel(channel_names) * n_samples), ...
    numel(channel_names), n_samples));
end
