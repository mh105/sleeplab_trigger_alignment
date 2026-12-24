function tests = test_restart_alignment
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testSharedSlopeAndReanchoredResampler(testCase)
[w,c] = fixture(-.056);
[fit,~,issue,report] = fit_recording_drift(w,c,{},'continuous');
verifyEmpty(testCase,issue)
verifyEqual(testCase,report.status,"verified")
verifyEqual(testCase,fit.restarts.shift_sec,-.056,'AbsTol',1e-10)
verifyEqual(testCase,fit.drift_sec_per_sec,7e-6,'AbsTol',1e-12)
verifyLessThan(testCase,fit.held_out_p95_sec(3),1e-10)
verifyEqual(testCase,physiology_delay(fit,w.time_sec),w.delay_sec,'AbsTol',1e-10)
% An ordinary amplifier break later in the night retains the new offset.
c.start_sec(3) = 9800;
local = segment_physiology_timing(fit,c,[0 5700;0 3200;0 2200]);
segment = table(1,500001,1000,.006,9e-6,'VariableNames', ...
    {'eeg_start_sample','eeg_end_sample','eeg_duration_sec', ...
     'trigger_intercept_sec','trigger_drift_sec_per_sec'});
for s = 1:3
    [offset,rate] = hd_sample_map(segment,1000,local(s));
    t = [0 600 1000];
    T = c.start_sec(s)+t;
    delay = .25+7e-6*T-.056*(s>=2);
    verifyEqual(testCase,offset+rate*t,500*(t+delay-.006)/(1+9e-6),'AbsTol',1e-8)
end
end

function testNoAutomaticStepOnOrdinaryOrLeadingGap(testCase)
[w,c] = fixture(.105);
verifyError(testCase,@()fit_recording_drift(w,c,{},'leading'), ...
    'fit_physiology_alignment:InvalidRestart')
c = rmfield(c,'restarts');
% A large unsupported shift must still fail the ordinary timing checks.
verifyError(testCase,@()fit_recording_drift(w,c,{},'continuous'), ...
    'fit_physiology_alignment:UnstableTiming')
end

function testTinyChangeUsesOrdinaryFit(testCase)
[w,c] = fixture(.002);
fit = fit_recording_drift(w,c,{},'continuous');
ordinary = fit_recording_drift(w,rmfield(c,'restarts'),{},'continuous');
verifyEqual(testCase,fit.restarts.shift_sec,0)
verifyEqual(testCase,fit.offset_sec,ordinary.offset_sec)
verifyEqual(testCase,fit.drift_sec_per_sec,ordinary.drift_sec_per_sec)
end

function testMultipleRestartsAndRateChange(testCase)
[w,c] = fixture([.05;-.08]);
zone = [1800 2400 -.037];
w.delay_sec = w.delay_sec+zone(3)*min(1,max(0,(w.time_sec-1800)/600));
fit = fit_physiology_alignment(w,c.duration_sec,[],c.usable_sec,zone,c.restarts);
verifyEqual(testCase,fit.restarts.shift_sec,[.05;-.08],'AbsTol',1e-10)
verifyEqual(testCase,physiology_delay(fit,w.time_sec),w.delay_sec,'AbsTol',1e-10)
local = segment_physiology_timing(fit,c,[0 5700;0 5400;0 5700]);
for s = 1:3
    rows = w.segment==s;
    verifyEqual(testCase,physiology_delay(local(s),w.local_sec(rows)), ...
        w.delay_sec(rows),'AbsTol',1e-10)
end
end

function testRejectMissingFlankEvenWhenGlobalFitIsGood(testCase)
[w,c] = fixture(.06);
w.status(w.segment==2 & w.local_sec<720) = "weak";
[fit,~,issue,r] = fit_recording_drift(w,c,{},'continuous');
verifyEmpty(testCase,fit)
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:RestartEvidence')
verifyEqual(testCase,r.status,"insufficient coverage")
end

function testRequireEvidenceForEachOffset(testCase)
[w,c] = fixture([.05;-.08]);
w.status(w.segment==2 & w.local_sec>=2600) = "weak";
verifyError(testCase,@()fit_recording_drift(w,c,{},'continuous'), ...
    'fit_physiology_alignment:RestartCoverage')
end

function testInteriorECGExcursionRequiresCorroboration(testCase)
[w,c] = fixture([.8;-.8]);
verifyError(testCase,@()fit_recording_drift(w,c,{},'continuous'), ...
    'fit_physiology_alignment:ECGOnlyReviewRequired')
eye = w;
eye.pair(:) = "EOG_M2";
fit = fit_recording_drift([w;eye],c,{},'continuous');
verifyEqual(testCase,fit.reference,"EOG_M2")
eye.delay_sec(eye.segment==2) = eye.delay_sec(eye.segment==2)-.05;
verifyError(testCase,@()fit_recording_drift([w;eye],c,{},'continuous'), ...
    'fit_physiology_alignment:ConflictingEstimates')
end

function [w,c] = fixture(shifts)
i = (1:numel(shifts))';
left = 6000*i-300;
right = left+600;
c.restarts = table(i,i+1,left-60,right-10,left,right,'VariableNames', ...
    {'before_segment','after_segment','flat_start_sec','flat_end_sec', ...
     'gap_start_sec','gap_end_sec'});
c.start_sec = [0;right];
c.duration_sec = 6000*(numel(i)+1);
c.usable_sec = [0 c.duration_sec];
t = (30:60:c.duration_sec)';
t(any(t>left' & t<right',2)) = [];
s = 1+sum(t>=right',2);
delay = .25+7e-6*t+(t>=right')*shifts;
w = table(s,t,t-c.start_sec(s),repmat("ECG",size(t)),ones(size(t)),delay, ...
    repmat("accepted",size(t)),'VariableNames', ...
    {'segment','time_sec','local_sec','pair','peak_r','delay_sec','status'});
end
