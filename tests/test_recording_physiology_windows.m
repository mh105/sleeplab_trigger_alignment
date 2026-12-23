function tests = test_recording_physiology_windows
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testRestartsPreserveEDFElapsedTimeAndMissingSegments(testCase)
% Short and long segments without any observations. The other two have
% opposite ECG polarities, different trigger slopes and a common EDF delay.
start = [0;360;8460;9660];
segments = table(1+128*(1234+start),[240;8000;1000;8000], ...
    'VariableNames',{'edf_start_sample','edf_duration_sec'});
intervals = [zeros(4,1) segments.edf_duration_sec];
intervals(4,2) = 7200;
local = {samples(0,0,1); samples(8000,360,1); samples(0,8460,1); samples(7200,9660,-1)};
[w,clock] = recording_physiology_windows(local,segments,128,intervals);
verifyEqual(testCase,clock.start_sec,start)
verifyEqual(testCase,clock.usable_sec,[0 16860])
verifyEqual(testCase,clock.duration_sec,17660)
verifyEqual(testCase,w.time_sec,w.local_sec+start(w.segment))
fit = fit_physiology_alignment(w,clock.duration_sec,[],clock.usable_sec);
verifyEqual(testCase,fit.offset_sec,0.56,'AbsTol',1e-10)
verifyEqual(testCase,fit.drift_sec_per_sec,8e-6,'AbsTol',1e-12)
timing = segment_physiology_timing(fit,clock,intervals);
for s = 1:4
    verifyEqual(testCase,timing(s).usable_sec,intervals(s,:))
    d = segments.edf_duration_sec(s);
    trigger = table(1,1+500*d,d,0.002*s,1e-5*s, ...
        'VariableNames',{'eeg_start_sample','eeg_end_sample','eeg_duration_sec', ...
        'trigger_intercept_sec','trigger_drift_sec_per_sec'});
    [offset,rate] = hd_sample_map(trigger,d,timing(s));
    t = [0 d];
    truth = 500*(t+0.56+8e-6*(start(s)+t)-0.002*s)/(1+1e-5*s);
    verifyEqual(testCase,offset+rate*t,truth,'AbsTol',1e-8)
end
end

function testManualLimitsKeepLocalExclusionsAndRejectOverlaps(testCase)
segments = table([1;640001],[4800;4800], ...
    'VariableNames',{'edf_start_sample','edf_duration_sec'});
a = samples(4800,0,1);
b = samples(4800,5000,1);
ranges = [60 4200;120 4440];
verifyError(testCase,@()recording_physiology_windows({a;b},segments,128,ranges), ...
    'recording_physiology_windows:WindowOutsideRange')
local = {a(2:70,:);b(3:74,:)};
[w,clock] = recording_physiology_windows(local,segments,128,ranges);
verifyEqual(testCase,clock.usable_sec,[60 9440])
verifyEqual(testCase,w.time_sec(w.segment==2),5000+b.time_sec(3:74))
segments.edf_start_sample(2) = 200;
verifyError(testCase,@()recording_physiology_windows(local,segments,128,ranges), ...
    'recording_physiology_windows:InvalidClock')
end

function testHoldoutUsesOnlyOtherWellDistributedReferenceWindows(testCase)
w = samples(30000,0,1);
w.segment = ones(height(w),1);
w.segment(241:245) = 2;
w.segment(246:end) = 3;
w.delay_sec(241:245) = w.delay_sec(241:245)+0.009;
fit = fit_physiology_alignment(w,30000,[]);
[regions,failure] = physiology_region_checks(w,fit,3);
verifyEmpty(testCase,failure)
verifyTrue(testCase,all(isnan(regions.holdout_median_sec([1 3]))))
verifyEqual(testCase,regions.holdout_median_sec(2),0.009,'AbsTol',1e-10)
verifyTrue(testCase,all(isfinite(regions.holdout_median_sec(4:end))))
end

function testProjectedSamplesSurviveResamplingButRealGapsStayEmpty(testCase)
% The EDF contains two 90 s interruptions. HD lost different amounts of
% time at those restarts. Only the middle segment has usable physiology.
duration = [180;3540;180];
edf_start = [0;270;3900];
hd_start = edf_start-[0;0.620;1.620];
c = [0.003;-0.005;0.007];
d = 1e-6*[10;12;9];
seg = table(1+128*edf_start,1+128*(edf_start+duration),duration, ...
    1+round(500*hd_start),1+round(500*(hd_start+duration)),duration,c,d, ...
    'VariableNames',{'edf_start_sample','edf_end_sample','edf_duration_sec', ...
    'eeg_start_sample','eeg_end_sample','eeg_duration_sec', ...
    'trigger_intercept_sec','trigger_drift_sec_per_sec'});
limits = [zeros(3,1) duration];
empty = samples(0,0,1);
local = {empty;samples(3540,270,1);empty};
[w,clock] = recording_physiology_windows(local,seg,128,limits);
fit = fit_physiology_alignment(w,clock.duration_sec,[],clock.usable_sec);
correction = segment_physiology_timing(fit,clock,limits);
data = cell(3,1);
for s = 1:3
    t = (0:duration(s)*500)/500;
    clinical = (c(s)+(1+d(s))*t-0.56-8e-6*edf_start(s))/(1+8e-6);
    data{s} = sin(2*pi*10*clinical);
end
edf = struct('Fs',256,'trigger_Fs',128,'DC_trace',zeros(1,4100*128));
[out,~,valid] = resample_eeg_segments(data,seg,edf,{'C3'},false,correction);
[aligned,mask] = concatenate_eeg_segments(out,seg,edf,{'C3'},valid);
verifyEqual(testCase,usable_edf_mask(mask,seg,edf,limits),mask)
for s = 1:3
    t = (80*256:100*256)/256;
    at = 1+(edf_start(s)+t)*256;
    verifyTrue(testCase,all(mask(at)))
    verifyEqual(testCase,aligned(at),sin(2*pi*10*t),'AbsTol',5e-4)
end
for start = [180 3810]
    gap = (start*256+1):((start+90)*256);
    verifyFalse(testCase,any(mask(gap)))
    verifyEqual(testCase,nnz(aligned(gap)),0)
end
end

function w = samples(duration,start,polarity)
time_sec = (30:60:duration)';
pair = repmat("ECG",size(time_sec));
peak_r = polarity*0.8*ones(size(time_sec));
delay_sec = 0.56+8e-6*(start+time_sec);
status = repmat("accepted",size(time_sec));
w = table(time_sec,pair,delay_sec,peak_r,status);
end
