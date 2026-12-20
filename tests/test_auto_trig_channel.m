function tests = test_auto_trig_channel
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'helper_functions'))
end

function testAsymmetricScaleAndNative64HzThroughMatching(testCase)
[trace, EEG, latency] = trigger_recording(64);
% A stray high pulse precedes validation. Each complete cycle ends in
% a touching 63/64 pair, with just three samples at each level.
trace(5:7) = 42.4;
pap = (trace + 100) / 200 * 615 - 305;
headers = [channel('TcPPG', 128), channel('PAP Leak', 64, -305, 310), ...
    channel('EDF Annotations', 64), channel('C3', 256, -1465, 1465)];
signals = {zeros(2*numel(trace), 1), pap, trace, ...
    repmat([-700; 700], 2*numel(trace), 1)};
[signalCell, Fs, label] = auto_trig_channel( ...
    struct('data_record_duration', 1), headers, signals);

verifyEqual(testCase, label, 'PAP Leak')
verifyEqual(testCase, Fs, 64)
verifyNumElements(testCase, signalCell, 1)
verifyEqual(testCase, signalCell{1}, trace, 'AbsTol', 1e-12)
verifyEqual(testCase, signals{2}, pap)
verifyEqual(testCase, headers(2).physical_min, -305)

[eeg, edf] = initialize_alignment_inputs(EEG, 500, signalCell{1}, Fs, 256);
[eeg, edf] = extract_triggers(eeg, edf);
verifyEqual(testCase, edf.validation_sequence_count, 1)
verifyEqual(testCase, edf.trig_index, latency(8:end))
verifyEqual(testCase, edf.event_table.type, eeg.event_table.type)
[result, eeg, edf] = match_triggers(eeg, edf);
verifyEqual(testCase, result.interval_tolerance_sec, 2/64)
segments = extract_segments(result, eeg, edf);
verifyEqual(testCase, height(segments), 1)
verifyEqual(testCase, segments.edf_start_sample, latency(8))
verifyEqual(testCase, segments.edf_end_sample, latency(end))
end

function testIdentityForTcPPGAndNonsecondRecords(testCase)
trace = trigger_recording(128);
% Two seconds per record, 256 samples per record.
[signals, Fs, label] = auto_trig_channel(struct('data_record_duration', 2), ...
    channel('TcPPG', 256), {trace});
verifyEqual(testCase, signals, {trace})
verifyEqual(testCase, Fs, 128)
verifyEqual(testCase, label, 'TcPPG')
end

function testDenseStartupNoiseDoesNotHideAValidChannel(testCase)
trace = trigger_recording(64);
noise = repmat([0; 45], 2000, 1);
signals = auto_trig_channel(struct('data_record_duration', 1), ...
    channel('DC', 64), {[noise; trace]});
verifyEqual(testCase, signals{1}, [noise; trace])
end

function testLateStartAndRestartUseTheSameCycleRulesAsMatcher(testCase)
[trace, ~, latency] = trigger_recording(256);
% Begin partway through the first cycle, without validation.
late = trace(latency(40):end);
header.data_record_duration = 1;
source = channel('Other DC', 256);
[signals, Fs] = auto_trig_channel(header, source, {late});
verifyEqual(testCase, signals{1}, late)
verifyEqual(testCase, Fs, 256)
% Complete cycles before a restart cannot qualify a short final run.
short = trace(1:latency(30));
verifyError(testCase, @() auto_trig_channel(header, source, {[trace; short]}), ...
    'auto_trig_channel:NoMatch')
signals = auto_trig_channel(header, source, {[short; trace]});
verifyEqual(testCase, signals{1}, [short; trace])
end

function testRejectsWrongTimingAndMappedLowCodes(testCase)
[trace, ~, latency] = trigger_recording(64);
irregular = trace;
% Disturb the same interval differently in each bounded cycle.
for k = 1:3
    pulse = latency(20 + (k-1)*50) + (0:2);
    irregular(pulse + 5*k) = irregular(pulse);
    irregular(pulse) = 0;
end
extra = trace;
extra(end-5:end-3) = 5.5;
header.data_record_duration = 1;
headers = [channel('Timing', 64), channel('Low code', 64)];
verifyError(testCase, @() auto_trig_channel(header, headers, {irregular, extra}), ...
    'auto_trig_channel:NoMatch')
signals = auto_trig_channel(header, [headers, channel('Other', 64)], ...
    {irregular, extra, trace});
verifyEqual(testCase, signals{1}, trace)
end

function testDoesNotGuessBetweenTwoValidSignals(testCase)
trace = trigger_recording(128);
verifyError(testCase, @() auto_trig_channel(struct('data_record_duration', 1), ...
    [channel('TcPPG', 128), channel('DC2', 128)], {trace, trace}), ...
    'auto_trig_channel:AmbiguousMatch')
end

function testNoCandidateWithUsableRateAndCalibration(testCase)
trace = trigger_recording(64);
headers = [channel('TcPPG', 64), channel('Bad', 64, 0, 0), ...
    channel('Low', 32), channel('Fractional ratio', 96), ...
    channel('High', 512), channel('Missing', 64, NaN, 100)];
signals = [{zeros(size(trace))}, repmat({trace}, 1, numel(headers)-1)];
verifyError(testCase, @() auto_trig_channel( ...
    struct('data_record_duration', 1), headers, signals), ...
    'auto_trig_channel:NoMatch')
end

function h = channel(label, samples, lo, hi)
if nargin == 2
    lo = -100;
    hi = 100;
end
h = struct('signal_labels', label, 'samples_in_record', samples, ...
    'physical_min', lo, 'physical_max', hi);
end

function [trace, EEG, latency] = trigger_recording(Fs)
% Three bounded cycles and a final partial cycle. Pulse widths approximate
% 50 ms. The last low pulse runs directly into the next high pulse.
width = round(.05 * Fs);
offsets = [(0:3), (4:48), 50 - width/Fs]';
times = [(1:.5:4)'; 6+offsets; 56+offsets; 106+offsets; 156+offsets(1:8)];
cycle = [repmat(64, 4, 1); repmat(63, 46, 1)];
codes = [1; 2; 4; 8; 16; 32; 64; repmat(cycle, 3, 1); cycle(1:8)];
levels = [5.9; 12; 18.1; 24.1; 30.2; 36.3; 42.4; ...
    36.3 + 6.1 * (codes(8:end) == 64)];
latency = round(times * Fs) + 1;
trace = zeros(165 * Fs, 1);
for i = 1:numel(latency)
    trace(latency(i) + (0:width-1)) = levels(i);
end
EEG.pnts = 165 * 500;
EEG.event = struct('type', cellstr(string(codes.')), ...
    'latency', num2cell(round(times.' * 500) + 1));
end
