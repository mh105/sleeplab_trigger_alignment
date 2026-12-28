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

function testLateRestartWithTwoGlobalBinsAndThreeLocalThirds(testCase)
[w,c] = late_restart(9600);
fit = fit_physiology_alignment(w,c.duration_sec,[],c.usable_sec,[],c.restarts);
verifyEqual(testCase,fit.restarts.shift_sec,.982,'AbsTol',1e-10)
verifyEqual(testCase,fit.drift_sec_per_sec,7e-6,'AbsTol',1e-12)
verifyEqual(testCase,fit.populated_bins(1),10)
verifySize(testCase,fit.local_holdout_p95_sec,[4 6])
verifyLessThan(testCase,max(fit.local_holdout_p95_sec(1,:)),1e-10)
verifyTrue(testCase,all(isnan(fit.local_holdout_p95_sec(2:4,:)),'all'))
% A nonzero usable start changes the global origin, not the local coverage.
w.time_sec = w.time_sec+300;
c.restarts{:,3:6} = c.restarts{:,3:6}+300;
shifted = fit_physiology_alignment(w,c.duration_sec+600,[],c.usable_sec+300,[],c.restarts);
verifyEqual(testCase,shifted.local_holdout_p95_sec(1,:), ...
    fit.local_holdout_p95_sec(1,:),'AbsTol',1e-10)
end

function testOneGlobalBinWouldWithholdTheEntireOffset(testCase)
[w,c] = late_restart(10920);
verifyError(testCase,@()fit_physiology_alignment(w,c.duration_sec,[],c.usable_sec,[],c.restarts), ...
    'fit_physiology_alignment:RestartCoverage')
end

function testContinuityAcrossOuterTriggerGapUsesAgreedClock(testCase)
[w,c] = outer_gap();
[fit,~,issue,r] = fit_recording_drift(w,c,{},'continuous');
verifyEmpty(testCase,issue)
verifyEqual(testCase,fit.reference,"Mastoid")
verifyEqual(testCase,fit.restarts.shift_sec,0)
verifyEqual(testCase,fit.drift_sec_per_sec,7e-6,'AbsTol',1e-12)
verifyEqual(testCase,r.reference,"ECG")
verifyEqual(testCase,r.status,"verified")
verifyGreaterThanOrEqual(testCase,min(r.matched_before,r.matched_after),5)
after = w;
after.delay_sec = w.delay_sec-physiology_delay(fit,w.time_sec);
delivered = verify_edf_restarts(w,fit,after);
verifyEqual(testCase,delivered.reference,"ECG")
% A second well-sampled pair cannot rescue lost ECG matches at delivery.
after.status(after.pair=="ECG" & after.segment==2) = "weak";
[delivered,issue] = verify_edf_restarts(w,fit,after);
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:RestartEvidence')
verifyEqual(testCase,delivered.reference,"ECG")
verifyEqual(testCase,delivered.matched_after,0)
end

function testOuterGapRequiresEvidenceAndNoContradiction(testCase)
[w,c] = outer_gap();
alone = w(w.pair=="Mastoid",:);
verifyError(testCase,@()fit_recording_drift(alone,c,{},'continuous'), ...
    'fit_physiology_alignment:RestartEvidence')
fit = fit_recording_drift(w,c,{},'continuous');
rows = w.pair=="Mastoid" & w.segment==2;
w.delay_sec(rows) = w.delay_sec(rows)+.030;
[report,issue] = verify_edf_restarts(w,fit);
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:RestartEvidence')
verifyEqual(testCase,report.conflict_pair,"Mastoid")
end

function testOpeningGapAlsoAllowsOnlyVerifiedContinuity(testCase)
[w,c] = outer_gap(1080);
[fit,~,issue,r] = fit_recording_drift(w,c,{},'continuous');
verifyEmpty(testCase,issue)
verifyEqual(testCase,fit.restarts.shift_sec,0)
verifyEqual(testCase,r.reference,"Mastoid")
verifyEqual(testCase,r.status,"verified")
% No substitution when the reference has enough data but disagrees.
rows = w.pair=="Mastoid" & w.segment==1;
w.delay_sec(rows) = w.delay_sec(rows)+.030;
[r,issue] = verify_edf_restarts(w,fit);
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:RestartEvidence')
verifyEqual(testCase,r.reference,"Mastoid")
end

function testNoContinuityFallbackForInsideOrWideRestart(testCase)
[w,c] = late_restart(10920);
c.start_sec = 0;
verifyError(testCase,@()fit_recording_drift(w,c,{},'continuous'), ...
    'fit_physiology_alignment:RestartCoverage')
[w,c] = outer_gap();
c.restarts.coarse_sec = 15;
verifyError(testCase,@()fit_recording_drift(w,c,{},'continuous'), ...
    'fit_physiology_alignment:RestartCoverage')
end

function [w,c] = outer_gap(left)
% A padded gap with physiological continuity. Two other full fits agree
% across the gap, even when the primary is sparse after a late gap.
if nargin==0, left = 10920; end
[w,c] = late_restart(left);
c.restarts.after_segment = 2;
c.start_sec = [0;c.restarts.gap_end_sec];
right = w.time_sec>=c.start_sec(2);
w.segment(right) = 2;
w.local_sec(right) = w.time_sec(right)-c.start_sec(2);
w.delay_sec(right) = w.delay_sec(right)-.982;
w.pair(:) = "Mastoid";
ecg = w;
ecg.pair(:) = "ECG";
ecg.delay_sec = ecg.delay_sec+.006;
eye = w;
eye.pair(:) = "EOG_bipolar";
if left>c.duration_sec/2, w.status(right & w.local_sec>=200) = "weak"; end
w = [w;ecg;eye];
end

function testRequireTwoInEveryThirdAndTenOverall(testCase)
[w,c] = late_restart(9600);
right = c.restarts.flat_end_sec;
third = 1+floor(3*(w.time_sec-right)/(c.duration_sec-right));
for counts = [4 2 4;4 1 5;3 3 3]'
    sparse = w;
    for j = 1:3
        idx = find(third==j);
        sparse.status(idx(counts(j)+1:end)) = "weak";
    end
    run = @()fit_physiology_alignment(sparse,c.duration_sec,[],c.usable_sec,[],c.restarts);
    if sum(counts)>=10 && all(counts>=2)
        fit = run();
        verifyEqual(testCase,fit.restarts.shift_sec,.982,'AbsTol',1e-10)
    else
        verifyError(testCase,run,'fit_physiology_alignment:RestartCoverage')
    end
end
end

function testLocalHoldoutCannotHideInPooledP95(testCase)
[w,c] = late_restart(9600);
% One corrupted point is below 5% of the entire recording, but exceeds
% 5% of its local third. Median-based intercepts stay unchanged.
w.delay_sec(end-1) = w.delay_sec(end-1)+.025;
verifyError(testCase,@()fit_physiology_alignment(w,c.duration_sec,[],c.usable_sec,[],c.restarts), ...
    'fit_physiology_alignment:PoorPrediction')
end

function [w,c] = late_restart(left)
% One continuous trigger clock, an EDF interruption near the end.
c.duration_sec = 12000;
c.usable_sec = [0 c.duration_sec];
right = left+15.25;
c.restarts = table(1,1,left,right,left,right,'VariableNames', ...
    {'before_segment','after_segment','flat_start_sec','flat_end_sec', ...
     'gap_start_sec','gap_end_sec'});
t = (30:60:c.duration_sec)';
t(t+33>left & t-33<right) = [];
delay = .25+7e-6*t+.982*(t>=right);
w = table(ones(size(t)),t,t,repmat("EOG_M2",size(t)),ones(size(t)),delay, ...
    repmat("accepted",size(t)),'VariableNames', ...
    {'segment','time_sec','local_sec','pair','peak_r','delay_sec','status'});
end

function testInteriorECGExcursionRequiresCorroboration(testCase)
[w,c] = fixture([.8;-.8]);
fit = fit_recording_drift(w,c,{},'continuous');
verifyEqual(testCase,char(fit.review_id),'fit_physiology_alignment:ECGOnlyReviewRequired')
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
