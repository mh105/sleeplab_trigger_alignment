function tests = test_physiology_resampling
tests = functiontests(localfunctions);
end

function setupOnce(~)
project_path = fileparts(fileparts(mfilename('fullpath')));
if isfolder(fullfile(project_path, 'helper_functions'))
    addpath(fullfile(project_path, 'helper_functions'))
end
end

function testZeroCorrectionPreservesTriggerMapping(testCase)
[segments, edf, data] = fixture(1, 10, 128);
data{1} = sin(2 * pi * 17 * (0:5000) / 500);
timing = struct('offset_sec', 0, 'drift_sec_per_sec', 0);
[original, ~, original_ranges] = resample_eeg_segments( ...
    data, segments, edf, {'Fp1'});
[corrected, ~, ranges] = resample_eeg_segments( ...
    data, segments, edf, {'Fp1'}, false, timing);
verifyEqual(testCase, corrected, original)
verifyEqual(testCase, original_ranges, [1 2561])
verifyEqual(testCase, ranges, original_ranges)
[expected, expected_mask] = concatenate_eeg_segments( ...
    original, segments, edf, {'Fp1'});
[output, mask] = concatenate_eeg_segments( ...
    corrected, segments, edf, {'Fp1'}, ranges);
verifyEqual(testCase, output, expected)
verifyEqual(testCase, mask, expected_mask)
end

function testOppositeCorrectionsStayInsideTheirSegments(testCase)
% Segment 1 has late HD, segment 2 early HD. In both, the first row
% marks clinical second 10 and the second marks clinical second 50.
[segments, edf, data] = fixture(2, 60, 64);
timing = struct('offset_sec', {0.25, -0.25}, ...
    'drift_sec_per_sec', {0.002, -0.002});
data{1}(1, 1 + 5135) = 1;  % 10.27 s
data{1}(2, 1 + 25175) = 1; % 50.35 s
data{2}(1, 1 + 4865) = 1;  %  9.73 s
data{2}(2, 1 + 24825) = 1; % 49.65 s
names = {'Fp1', 'VEOGL'};
[resampled, ~, ranges] = resample_eeg_segments( ...
    data, segments, edf, names, false, timing);
last_1 = floor(59.75 * 256 / 1.002) + 1;
first_2 = ceil(0.25 * 256 / 0.998) + 1;
verifyEqual(testCase, ranges, [1 last_1; first_2 60 * 256 + 1])
for s = 1:2
    verifySize(testCase, resampled{s}, [2 60 * 256 + 1])
    [~, peaks] = max(resampled{s}, [], 2);
    verifyEqual(testCase, peaks, [10; 50] * 256 + 1)
end
verifyEqual(testCase, nnz(resampled{1}(:, last_1+1:end)), 0)
verifyEqual(testCase, nnz(resampled{2}(:, 1:first_2-1)), 0)

% Even a nonzero padding value cannot leak into the exported interval.
resampled{1}(:, last_1+1:end) = 99;
resampled{2}(:, 1:first_2-1) = 99;
[aligned, mask] = concatenate_eeg_segments( ...
    resampled, segments, edf, names, ranges);
expected_mask = false(1, 123 * 256);
expected_mask(256 + (1:last_1)) = true;
expected_mask(62 * 256 + (first_2:(60 * 256 + 1))) = true;
verifyEqual(testCase, mask, expected_mask)
verifyEqual(testCase, nnz(aligned(:, ~mask)), 0)
verifyEqual(testCase, aligned(:, mask), ...
    [resampled{1}(:, 1:last_1), resampled{2}(:, first_2:end)])
end

function testFractionalOffsetComposesWithTriggerDrift(testCase)
% A nonintegral HD clock rate prevents accidentally using nominal 500 Hz.
[segments, edf, data] = fixture(1, 240, 128);
segments.eeg_end_sample = segments.eeg_end_sample + 3;
timing = struct('offset_sec', 0.1863, 'drift_sec_per_sec', -0.000123);
hd_time = (0:120003) * 240 / 120003;
clinical_time = (hd_time - timing.offset_sec) / ...
    (1 + timing.drift_sec_per_sec);
data{1} = sin(2 * pi * 10 * clinical_time);
[resampled, ~, ranges] = resample_eeg_segments( ...
    data, segments, edf, {'Fp1'}, false, timing);
time = (0:240*256) / 256;
interior = time >= 80 & time < 160;
verifyEqual(testCase, resampled{1}(interior), ...
    sin(2 * pi * 10 * time(interior)), 'AbsTol', 5e-4)
verifyEqual(testCase, ranges, [1 floor((240 - 0.1863) * 256 / ...
    (1 - 0.000123)) + 1])
end

function testAllTriggerFitControlsBothEdgesAndFinalMask(testCase)
[s, edf, data] = fixture(1,60,64);
s.eeg_duration_sec = 60;
s.trigger_intercept_sec = 0.010;
s.trigger_drift_sec_per_sec = -0.0004;
% HD support on the fitted EDF clock is [0.010, 59.986] seconds.
data{1} = cos(2*pi*10*(0:30000)/500);
[trigger_only,~,range] = resample_eeg_segments(data,s,edf,{'Fp1'});
verifyEqual(testCase,range,[4 15357])
verifyEqual(testCase,nnz(trigger_only{1}([1:3 15358:end])),0)
[~,mask] = concatenate_eeg_segments(trigger_only,s,edf,{'Fp1'},range);
verifyEqual(testCase,find(mask),256+(4:15357))

% The physiological correction cancels the trigger fit. Applying the
% trigger-only mask first would incorrectly discard both HD endpoints.
timing = struct('offset_sec',0.010,'drift_sec_per_sec',-0.0004);
[corrected,~,range] = resample_eeg_segments(data,s,edf,{'Fp1'},false,timing);
verifyEqual(testCase,range,[1 15361])
% Compare with the same filters on an unshifted clock, including their
% edge transients. Filtering need not preserve the raw endpoint values.
s.trigger_intercept_sec = 0;
s.trigger_drift_sec_per_sec = 0;
unshifted = resample_eeg_segments(data,s,edf,{'Fp1'});
verifyEqual(testCase,corrected{1},unshifted{1},'AbsTol',1e-9)
end

function testAllTriggerFitWithFractionalPhysiologicalCorrection(testCase)
[s, edf, data] = fixture(1,240,128);
s.eeg_duration_sec = 240;
s.trigger_intercept_sec = -0.0073;
s.trigger_drift_sec_per_sec = 45e-6;
timing = struct('offset_sec',0.1655,'drift_sec_per_sec',-0.000123);
% Synthesize HD samples by applying the two forward time relations.
trigger_time = -0.0073 + (1+45e-6)*(0:120000)/500;
clinical_time = (trigger_time-0.1655)/(1-0.000123);
data{1} = sin(2*pi*10*clinical_time);
[out,~,range] = resample_eeg_segments(data,s,edf,{'Fp1'},false,timing);
t = (0:240*256)/256;
inside = t >= 80 & t < 160;
verifyEqual(testCase,out{1}(inside),sin(2*pi*10*t(inside)),'AbsTol',5e-4)
verifyEqual(testCase,range,[1 floor(clinical_time(end)*256)+1])
end

function testIncompleteOrInvalidTriggerFitCannotFallBackToEndpoints(testCase)
[s, edf, data] = fixture(1,4,128);
apply = @(segment) resample_eeg_segments(data,segment,edf,{'C3'});
s.eeg_duration_sec = 4;
s.trigger_intercept_sec = 0;
verifyError(testCase,@() apply(s),'hd_sample_map:IncompleteFit')
s.trigger_drift_sec_per_sec = -1;
verifyError(testCase,@() apply(s),'hd_sample_map:InvalidFit')
s.trigger_drift_sec_per_sec = 0;
s.trigger_intercept_sec = NaN;
verifyError(testCase,@() apply(s),'hd_sample_map:InvalidFit')
end

function testShiftedGridDoesNotPinEndpoints(testCase)
[segments, edf, data] = fixture(2, 4, 128);
timing = struct('offset_sec', {0.25, -0.25}, ...
    'drift_sec_per_sec', {0, 0});
data{1}(126) = 1;
data{2}(end - 125) = 1;
[resampled, ~, ranges] = resample_eeg_segments( ...
    data, segments, edf, {'Fp1'}, false, timing);
verifyEqual(testCase, ranges, [1 961; 65 1025])
[~, first_peak] = max(resampled{1});
[~, last_peak] = max(resampled{2});
verifyEqual(testCase, first_peak, 1)
verifyEqual(testCase, last_peak, 1025)
end

function testInvalidOrUnsupportedMapsAreRejected(testCase)
[segments, edf, data] = fixture(1, 4, 64);
apply = @(t) resample_eeg_segments(data, segments, edf, {'C3'}, false, t);
timing = struct('offset_sec', 0, 'drift_sec_per_sec', 0);
verifyError(testCase, @() apply([timing timing]), ...
    'resample_eeg_segments:InvalidTiming')
timing.offset_sec = NaN;
verifyError(testCase, @() apply(timing), ...
    'resample_eeg_segments:InvalidTiming')
timing.offset_sec = 0;
timing.drift_sec_per_sec = -1;
verifyError(testCase, @() apply(timing), ...
    'resample_eeg_segments:InvalidTiming')
timing.offset_sec = -4.1;
timing.drift_sec_per_sec = 0;
verifyError(testCase, @() apply(timing), ...
    'resample_eeg_segments:InsufficientOverlap')
end

function testInvalidMaskRangesAreRejected(testCase)
[segments, edf] = fixture(1, 4, 64);
place = @(r) concatenate_eeg_segments( ...
    {ones(1, 1025)}, segments, edf, {'C3'}, r);
for bad = {[0 5], [3.5 5], [3 2], [3 1026], [1 3; 1 3], [NaN 3]}
    verifyError(testCase, @() place(bad{1}), ...
        'concatenate_eeg_segments:InvalidSampleRange')
end
end

function testSignedChangesComposeWithTriggersAndSurviveRestarts(testCase)
[segments, edf, data] = fixture(2,240,128);
segments.eeg_duration_sec = [240;240];
segments.trigger_intercept_sec = [-0.004;0.006];
segments.trigger_drift_sec_per_sec = [25e-6;-19e-6];
clock.start_sec = [0;241];
fit = struct('reference',"ECG",'offset_sec',-0.024,'drift_sec_per_sec',12e-6, ...
    'zones',[89.025 107.137 0.049; 133.179 154.292 -0.010; 341 363 0.021]);
timing = segment_physiology_timing(fit,clock,[0 240;0 240]);
for s = 1:2
    trigger_time = segments.trigger_intercept_sec(s) + ...
        (1+segments.trigger_drift_sec_per_sec(s))*(0:120000)/500;
    data{s} = sin(2*pi*10*trigger_time);
end
[out,~,ranges] = resample_eeg_segments(data,segments,edf,{'C3'},false,timing);
t = (0:240*256)/256;
for s = 1:2
    global_t = t+clock.start_sec(s);
    % Independent reference evaluated at every output sample. Check both
    % changes including fractional boundaries, and the retained offset.
    extra = interp1([0 89.025 107.137 133.179 154.292 341 363 481], ...
        [0 0 .049 .049 .039 .039 .060 .060],global_t);
    source_t = t-.024+12e-6*global_t+extra;
    inside = t >= 80 & t < 160;
    verifyEqual(testCase,out{s}(inside),sin(2*pi*10*source_t(inside)), ...
        'AbsTol',5e-4)
    native = (source_t-segments.trigger_intercept_sec(s))/(1+segments.trigger_drift_sec_per_sec(s));
    valid = native >= 0 & native <= 240;
    verifyEqual(testCase,ranges(s,:),[find(valid,1) find(valid,1,'last')])
    verifyEqual(testCase,nnz(out{s}(~valid)),0)
end
[~,mask] = concatenate_eeg_segments(out,segments,edf,{'C3'},ranges);
verifyFalse(testCase,any(mask(241*256+2:242*256)))
end

function testZoneAntialiasingCoversFastAndSlowParts(testCase)
[s, edf, data] = fixture(1,240,128);
timing = struct('offset_sec',0,'drift_sec_per_sec',0, ...
    'zones',[80 120 .2;120 160 -.2]);
% A 0.5 percent speed increase makes 502.5 source samples span 1 EDF
% second, and the decrease makes 497.5 source samples span 1 second.
data{1} = [sin(2*pi*120*(0:120000)/497.5); cos(2*pi*128*(0:120000)/502.5)];
out = resample_eeg_segments(data,s,edf,{'C3','C4'},false,timing);
t = (0:240*256)/256;
slow = t >= 130 & t < 150;
fast = t >= 90 & t < 110;
verifyEqual(testCase,sqrt(2*mean(out{1}(1,slow).^2)),1,'AbsTol',1e-3)
verifyLessThan(testCase,sqrt(mean(out{1}(2,fast).^2)),1.2e-4)
end

function testEdgeMasksUseFinalClockAndPriorZones(testCase)
[s, edf, data] = fixture(1,10,64);
timing = struct('offset_sec',-.05,'drift_sec_per_sec',0, ...
    'zones',[-30 -10 .030;0 5 .080;5 10 -.040]);
% Both support edges fall inside a zone. The first starts after the
% previous zone has already shifted the clock by +30 ms.
[~,~,valid] = resample_eeg_segments(data,s,edf,{'C3'},false,timing);
verifyEqual(testCase,valid,1+[ceil(.020*256/1.016) floor((10-.100)*256/.992)])
timing.zones = timing.zones(1,:);
[offset,rate,knots] = hd_sample_map(s,10,timing);
verifyEqual(testCase,offset,-10,'AbsTol',1e-12)
verifyEqual(testCase,rate,500)
verifyEmpty(testCase,knots)
end

function testSingleInteriorZone(testCase)
[s,~,~] = fixture(1,240,128);
timing = struct('offset_sec',.1,'drift_sec_per_sec',0,'zones',[70 110 .02]);
[~,~,knots] = hd_sample_map(s,240,timing);
verifyEqual(testCase,knots,[0 .1;70 70.1;110 110.12;240 240.12].*[1 500],'AbsTol',1e-9)
end

function testInvalidZonesDoNotReachTheInterpolator(testCase)
[s, edf, data] = fixture(1,4,128);
apply = @(z)resample_eeg_segments(data,s,edf,{'C3'},false, ...
    struct('offset_sec',0,'drift_sec_per_sec',0,'zones',z));
for z = {[1 1 .03],[1 2 -1],[1 2 NaN],[1 2 .03;1.5 3 .02],[1 2]}
    verifyError(testCase,@()apply(z{1}),'resample_eeg_segments:InvalidTiming')
end
end

function [segments, edf, data] = fixture(count, duration_sec, trigger_Fs)
% One second before, between and after all segments.
starts = 1 + (0:count-1)' * (duration_sec + 1);
eeg_start_sample = starts * 500 + 1;
eeg_end_sample = eeg_start_sample + duration_sec * 500;
edf_start_sample = starts * trigger_Fs + 1;
edf_end_sample = edf_start_sample + duration_sec * trigger_Fs;
segments = table(eeg_start_sample, eeg_end_sample, ...
    edf_start_sample, edf_end_sample);
edf.Fs = 256;
edf.trigger_Fs = trigger_Fs;
edf.DC_trace = zeros((starts(end) + duration_sec + 1) * trigger_Fs, 1);
data = repmat({zeros(1, duration_sec * 500 + 1)}, count, 1);
end
