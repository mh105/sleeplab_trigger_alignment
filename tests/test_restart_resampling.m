function tests = test_restart_resampling
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testEachShiftAccumulatesOnceAcrossMixedBreaks(testCase)
clock.start_sec = [0;300;600;900];
fit = struct('reference',"ECG",'offset_sec',.321,'drift_sec_per_sec',4e-6, ...
    'zones',[50 65 .012;475 510 -.024]);
fit.restarts = restarts([1;1;2;2],[1;2;2;2],[120;245;410;455], ...
    [135.25;298;425.25;467],[.98;-.056;-.42;.084]);
fit.restarts.gap_start_sec(2) = 250;
fit.restarts.gap_end_sec(2) = 300;
timing = segment_physiology_timing(fit,clock,repmat([0 250],4,1));
verifyEqual(testCase,timing(2).restarts.flat_start_sec,[110;155])
verifyEqual(testCase,timing(2).restarts.gap_end_sec,[125.25;167])
verifyEmpty(testCase,timing(3).restarts)
for s = 1:4
    t = (0:.25:250)';
    T = clock.start_sec(s)+t;
    expected = .321 + 4e-6*T + .98*(T>=135.25) - .056*(T>=300) ...
        - .42*(T>=425.25) + .084*(T>=467) ...
        + .012*min(1,max(0,(T-50)/15)) - .024*min(1,max(0,(T-475)/35));
    verifyEqual(testCase,physiology_delay(timing(s),t),expected,'AbsTol',1e-12)
end
end

function testContinuousTriggerClockAndExactRestartPadding(testCase)
[s,edf,timing] = fixture();
% One uninterrupted HD clock. The apparent rates across either gap
% would violate the anti-alias filter limits if used for its design.
trigger_time = s.trigger_intercept_sec + ...
    (1+s.trigger_drift_sec_per_sec)*(0:240*500)/500;
data = {sin(2*pi*10*trigger_time)};
[out,~,bounds] = resample_eeg_segments(data,s,edf,{'C3'},false,timing);
t = (0:240*256)/256;
gaps = (t>=93.25 & t<103.5) | (t>=120 & t<135.25);
delay = .322+4e-6*t + .982*(t>=103.5) - 1.21*(t>=135.25) ...
    + .012*min(1,max(0,(t-108)/8));
target = t+delay;
inside = t>=80 & t<=160 & ~gaps;
verifyEqual(testCase,nnz(out{1}(gaps)),0)
verifyEqual(testCase,out{1}(inside),sin(2*pi*10*target(inside)),'AbsTol',5e-4)
supported = target>=trigger_time(1) & target<=trigger_time(end);
verifyEqual(testCase,bounds,[find(supported,1) find(supported,1,'last')])
verifyEqual(testCase,nnz(out{1}(~supported)),0)
end

function testNoShiftStillMasksOnlyTheFlatline(testCase)
[s,edf,timing] = fixture();
timing.restarts = restarts(1,1,90+1/512,100+1/512,0);
timing.zones = [];
data = {cos(2*pi*12*(0:240*500)/500)};
original = resample_eeg_segments(data,s,edf,{'C3'},false,rmfield(timing,'restarts'));
out = resample_eeg_segments(data,s,edf,{'C3'},false,timing);
masked = (1:10*256)+90*256+1;
verifyEqual(testCase,nnz(out{1}(masked)),0)
neighbors = [masked(1)-1 masked(end)+1];
verifyEqual(testCase,out{1}(neighbors),original{1}(neighbors),'AbsTol',1e-5)
verifyGreaterThan(testCase,min(abs(out{1}(neighbors))),.01)
end

function testWideOutageClipsBothEdgesWithoutExtendingHdSupport(testCase)
[s,edf] = fixture();
s = s([1 1],:);
starts = [10.125;310.125];
s.edf_start_sample = 1+starts*edf.trigger_Fs;
s.edf_end_sample = s.edf_start_sample+240*edf.trigger_Fs;
s.eeg_start_sample(2) = 1+300*500;
s.eeg_end_sample(2) = 1+540*500;
s.trigger_intercept_sec(:) = 0;
s.trigger_drift_sec_per_sec(:) = 0;
% The first edge falls between samples. The second is the first
% recovered sample, inclusive. An HD advance also trims the far end.
edf.wide_outage_sec = starts.'+[180+1/512 40];
edf.DC_trace = zeros(1,560*edf.trigger_Fs);
timing = repmat(struct('offset_sec',0,'drift_sec_per_sec',0),2,1);
timing(2).offset_sec = 121;
x = cos(2*pi*9.5*(0:240*500)/500);
[out,~,bounds] = resample_eeg_segments({x,x},s,edf,{'C3'},false,timing);
verifyEqual(testCase,bounds,[1 180*256+1;40*256+1 119*256+1])
verifyEqual(testCase,nnz(out{1}(bounds(1,2)+1:end)),0)
verifyEqual(testCase,nnz(out{2}(1:bounds(2,1)-1)),0)
verifyEqual(testCase,nnz(out{2}(bounds(2,2)+1:end)),0)
verifyEqual(testCase,out{1}(bounds(1,2)),1,'AbsTol',5e-4)
verifyEqual(testCase,out{2}(bounds(2,1)),-1,'AbsTol',5e-4)
[~,mask] = concatenate_eeg_segments(out,s,edf,{'C3'},bounds);
t = (0:numel(mask)-1)/edf.Fs;
verifyEqual(testCase,mask,(t>=starts(1) & t<edf.wide_outage_sec(1)) | ...
    (t>=edf.wide_outage_sec(2) & t<=starts(2)+119))
end

function testRejectOverlappingRampOrReversedSourceClock(testCase)
[s,edf,timing] = fixture();
apply = @(t)resample_eeg_segments({zeros(1,240*500+1)},s,edf,{'C3'},false,t);
bad = timing;
bad.zones = [90 95 .02];
verifyError(testCase,@()apply(bad),'resample_eeg_segments:InvalidTiming')
bad = timing;
bad.restarts.shift_sec(1) = -11;
verifyError(testCase,@()apply(bad),'resample_eeg_segments:InvalidTiming')
verifyError(testCase,@()hd_sample_map(s,240,timing),'hd_sample_map:RequiresKnots')
end

function [s,edf,timing] = fixture()
s = table(1,240*500+1,1,240*128+1,240,.0028,8.5e-6,'VariableNames', ...
    {'eeg_start_sample','eeg_end_sample','edf_start_sample','edf_end_sample', ...
    'eeg_duration_sec','trigger_intercept_sec','trigger_drift_sec_per_sec'});
edf = struct('Fs',256,'trigger_Fs',128);
timing = struct('offset_sec',.322,'drift_sec_per_sec',4e-6,'zones',[108 116 .012]);
timing.restarts = restarts([1;1],[1;1],[93.25;120],[103.5;135.25],[.982;-1.21]);
end

function r = restarts(before,after,left,right,shift)
r = table(before,after,left,right,left,right,shift,'VariableNames', ...
    {'before_segment','after_segment','flat_start_sec','flat_end_sec', ...
     'gap_start_sec','gap_end_sec','shift_sec'});
end
