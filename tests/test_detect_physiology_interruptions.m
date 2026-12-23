function tests = test_detect_physiology_interruptions
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testNoTimeLossWithGapDriftAndIsolatedSpuriousLags(testCase)
[w,seg,eeg,timing] = recording();
w.status(43:58) = "bad signal";
w.delay_sec([12,84]) = -0.9;
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEmpty(testCase,failure)
gap = rows(rows.gap_sec>480,:);
verifyEqual(testCase,gap.gap_sec,1020)
verifyEqual(testCase,gap.step_sec,0,'AbsTol',1e-10)
verifyFalse(testCase,any(rows.is_failure))
end

function testPositiveStepAcrossGapWithNoMarkersSuggestsEDF(testCase)
[w,seg,eeg,timing] = recording();
w.status(43:58) = "ambiguous";
w.delay_sec(51:end) = w.delay_sec(51:end)+0.620;
% Simulate a global line that absorbed part of the change. The measured
% residual contrast shrinks, while the level-change model recovers 620 ms.
timing.drift_sec_per_sec = timing.drift_sec_per_sec + 10e-6;
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:TimingJump')
jump = rows(rows.is_failure,:);
verifyEqual(testCase,jump.step_sec,0.620,'AbsTol',1e-10)
verifyEqual(testCase,jump.residual_change_sec,0.620-1140*10e-6,'AbsTol',1e-10)
verifyGreaterThan(testCase,jump.loss_reduction_sec,0.250)
verifyGreaterThan(testCase,jump.threshold_sec,rows.threshold_sec(1))
verifyEqual(testCase,[jump.before_sec,jump.after_sec],[2490 3510])
verifyEqual(testCase,jump.n_per_side,8)
verifyEqual(testCase,jump.amplifier_status,"absent")
verifyEqual(testCase,jump.suspected_system,"EDF")
seg.trigger_mode = "continuous";
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEmpty(testCase,rows)
verifyEmpty(testCase,failure)
end

function testOnlyTransitionAndProjectedBracketsCanFail(testCase)
[w,seg,eeg,timing] = recording();
observed = w.time_sec <= seg.last_pair_sec;
% An anchored change right before the last pair must not leak into the
% projected interval via overlapping comparison windows.
w.delay_sec(1:24) = w.delay_sec(1:24)-0.620;
w.status(1:12) = "search limit";
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEmpty(testCase,failure)
verifyTrue(testCase,all(rows.after_sec > seg.last_pair_sec))
for step = [-1.42 -0.62 0.62 1]
    [w,seg,eeg,timing] = recording();
    w.delay_sec(~observed) = w.delay_sec(~observed)+step;
    [rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
    verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:TimingJump')
    jump = rows(rows.is_failure,:);
    verifyEqual(testCase,jump.step_sec,step,'AbsTol',1e-10)
    verifyEqual(testCase,[jump.before_sec,jump.after_sec],[1470 1530])
end
end

function testTransitionNeedsComparableMeasurements(testCase)
[w,seg,eeg,timing] = recording();
w.pair(w.time_sec <= seg.last_pair_sec) = "EOG_M2";
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
verifyEqual(testCase,rows.status(rows.is_failure),"unverified transition")
% One accepted comparison on each side is too little for a robust step.
w.pair(25) = "ECG";
[~,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
w.pair(23:24) = "ECG";
[~,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEmpty(testCase,failure)
end

function testNegativeStepWithPairedMarkersSuggestsHD(testCase)
[w,seg,eeg,timing] = recording();
seg.trigger_intercept_sec = 0.007;
seg.trigger_drift_sec_per_sec = 1e-5;
eeg.amplifier_interruptions = marker(seg,3000);
w.delay_sec(51:end) = w.delay_sec(51:end)-0.620;
w = w(w.time_sec>900 & w.time_sec<5400,:);
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[900 5400],timing);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:TimingJump')
jump = rows(rows.is_failure,:);
verifyEqual(testCase,jump.amplifier_status,"paired")
verifyEqual(testCase,jump.sign_suggests,"HD-EEG")
verifyEqual(testCase,jump.suspected_system,"HD-EEG")
verifyEqual(testCase,[jump.before_sec,jump.after_sec],[2970 3030])
end

function testSmallResidualDoesNotImplyLossAndSignsCanConflict(testCase)
[w,seg,eeg,timing] = recording();
w.delay_sec(51:end) = w.delay_sec(51:end)+0.020;
[~,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEmpty(testCase,failure)
w.delay_sec(51:end) = w.delay_sec(51:end)+0.600;
eye = w;
eye.pair(:) = "EOG_M2";
eye.delay_sec(51:end) = eye.delay_sec(51:end)-1.240;
[rows,~] = detect_physiology_interruptions([w;eye],seg,eeg,[0 6000],timing);
jump = rows(rows.is_failure,:);
verifyEqual(testCase,sort(jump.sign_suggests),["EDF";"HD-EEG"])
verifyEqual(testCase,jump.suspected_system,["uncertain";"uncertain"])
end

function testConflictingSignAndMarkersRemainUncertain(testCase)
[w,seg,eeg,timing] = recording();
eeg.amplifier_interruptions = marker(seg,3000);
w.delay_sec(51:end) = w.delay_sec(51:end)+0.620;
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
jump = rows(rows.is_failure,:);
verifyEqual(testCase,jump.sign_suggests,"EDF")
verifyEqual(testCase,jump.marker_suggests,"HD-EEG")
verifyEqual(testCase,jump.amplifier_status,"paired")
verifyEqual(testCase,jump.suspected_system,"uncertain")
verifyTrue(testCase,contains(failure.message,'EDF'))
verifyTrue(testCase,contains(failure.message,'paired'))
eeg.amplifier_interruptions = marker(seg,1750);
w.delay_sec(51:end) = w.delay_sec(51:end)-1.240;
[rows,~] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
jump = rows(rows.is_failure,:);
verifyEqual(testCase,jump.amplifier_status,"absent")
verifyEqual(testCase,jump.marker_suggests,"EDF")
verifyEqual(testCase,jump.sign_suggests,"HD-EEG")
verifyEqual(testCase,jump.suspected_system,"uncertain")
end

function testMarkerAloneBlocksLeadingAndMissingReconnectIsUncertain(testCase)
[w,seg,eeg,timing] = recording();
eeg.amplifier_interruptions = marker(seg,3000);
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
verifyEqual(testCase,rows.status(rows.is_failure),"amplifier marker")
verifyEqual(testCase,rows.before_sec(rows.is_failure),3000,'AbsTol',1e-10)
eeg.amplifier_interruptions.reconnect_latency = NaN;
eeg.amplifier_interruptions.pairing_status = "missing_reconnect";
w.delay_sec(51:end) = w.delay_sec(51:end)-0.620;
[rows,~] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEqual(testCase,rows.amplifier_status(rows.is_failure),"missing_reconnect")
verifyEqual(testCase,rows.suspected_system(rows.is_failure),"uncertain")
end

function testDisconnectInsideShortGapAfterLastPairStopsEvenWithGoodGlobalFit(testCase)
[w,seg,eeg,timing] = recording();
seg.last_pair_sec = 1487;
w.peak_r = ones(height(w),1);
w = [w;w;w];
w.pair = repelem(["ECG";"EOG_M2";"EOG_bipolar"],100);
gap = abs(w.time_sec-3000)<180;
w.status(gap) = "bad signal";
w.delay_sec(gap) = NaN;
% A temporary signal dropout alone is allowed, as in sas_022.
[~,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEmpty(testCase,failure)
fit = fit_physiology_alignment(w,6000,1);
verifyEqual(testCase,numel(fit.support),3)
% The identical gap with a recorded disconnect must never be bridged.
eeg.amplifier_interruptions = marker(seg,3000);
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
verifyEqual(testCase,rows.status(rows.is_failure),"amplifier marker")
verifyGreaterThan(testCase,rows.before_sec(rows.is_failure),seg.last_pair_sec)
end

function testLeadingCoverageUsesAllPairsButComparesLikeWithLike(testCase)
[w,seg,eeg,timing] = recording();
eog = w;
eog.pair(:) = "EOG_M2";
eog.delay_sec = eog.delay_sec+0.010;
w.status(35:67) = "weak";
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
verifyEqual(testCase,rows.status(rows.is_failure),"coverage gap")
[~,failure] = detect_physiology_interruptions([w;eog],seg,eeg,[0 6000],timing);
verifyEmpty(testCase,failure)
seg.trigger_mode = "continuous";
[~,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEmpty(testCase,failure)
end

function testLeadingSearchLimitAndTerminalEvidenceLoss(testCase)
[w,seg,eeg,timing] = recording();
w.status(24:26) = "search limit";
[rows,~] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEqual(testCase,rows.status(rows.is_failure),"search loss")
w.status(24:26) = "accepted";
w.status(50:52) = "search limit";
[rows,~] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEqual(testCase,rows.status(rows.is_failure),"search loss")
w.status(50:52) = "accepted";
w.status(90:end) = "weak";
[rows,~] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEqual(testCase,rows.status(rows.is_failure),"coverage gap")
[~,failure] = detect_physiology_interruptions(w(1:89,:),seg,eeg,[0 5340],timing);
verifyEmpty(testCase,failure)
end

function testShortWindowsUseTheirOwnMarkerRadiusAndElapsedTime(testCase)
[w,seg,eeg,timing] = recording();
seg.last_pair_sec = 240;
seg.edf_duration_sec = 1094;
seg.eeg_duration_sec = 1094;
seg.eeg_end_sample = seg.eeg_start_sample + 1094*500;
w = w(1:36,:);
w.time_sec = (22:30:1072)';
w.delay_sec = 0.44 + 8.2e-6*w.time_sec;
w.status(10:14) = "search limit";
[~,failure] = detect_physiology_interruptions(w,seg,eeg,[0 1094],timing);
verifyEmpty(testCase,failure)
w.status(15) = "search limit";
[checks,~] = detect_physiology_interruptions(w,seg,eeg,[0 1094],timing);
verifyEqual(testCase,checks.status(checks.is_failure),"search loss")

w.status(:) = "accepted";
w.delay_sec(19:end) = w.delay_sec(19:end) - 0.620;
% A 30 s window includes a marker up to 15 + 2.5 s past its center.
for delta = [17.25 17.75]
    eeg.amplifier_interruptions = marker(seg,w.time_sec(19)+delta);
    [checks,~] = detect_physiology_interruptions(w,seg,eeg,[0 1094],timing);
    expected = ["paired","absent"];
    verifyEqual(testCase,checks.amplifier_status(checks.is_failure),expected(1+(delta>17.5)))
end
end

function testProjectionRequiresConfirmedDeliveryAtEnd(testCase)
[w,seg,eeg,timing] = recording();
w.peak_r = ones(height(w),1);
after = w;
after.delay_sec(:) = 0;
after.status(90:end) = "weak";
% Pooled accuracy and count still pass after losing the final 11 minutes.
[delivery,confirmed] = verify_physiology_alignment(w,after,timing,6000,[]);
verifyEqual(testCase,delivery.matched,89)
zero = struct('offset_sec',0,'drift_sec_per_sec',0);
[checks,failure] = detect_physiology_interruptions(confirmed,seg,eeg,[0 6000],zero);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
verifyEqual(testCase,checks.status(checks.is_failure),"coverage gap")
end

function testNoUsableWindowsStillReturnsDiagnostics(testCase)
[w,seg,eeg,timing] = recording();
w.status(:) = "bad signal";
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],timing);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
verifyEqual(testCase,rows.status,"coverage gap")
verifyEqual(testCase,rows.gap_sec,6000-seg.last_pair_sec)
end

function [w,seg,eeg,timing] = recording()
time_sec = (30:60:5999)';
pair = repmat("ECG",100,1);
delay_sec = 0.44+8.2e-6*time_sec;
status = repmat("accepted",100,1);
w = table(time_sec,pair,delay_sec,status);
seg = table(2,200001,3200001,6000,6000,"leading",1500,'VariableNames', ...
    {'segment_index','eeg_start_sample','eeg_end_sample', ...
    'eeg_duration_sec','edf_duration_sec','trigger_mode','last_pair_sec'});
eeg.amplifier_interruptions = table();
timing = struct('reference',"ECG",'offset_sec',0.44,'drift_sec_per_sec',8.2e-6);
end

function events = marker(seg,t)
[offset,rate] = hd_sample_map(seg,seg.edf_duration_sec);
disconnect_latency = round(seg.eeg_start_sample+offset+t*rate);
reconnect_latency = disconnect_latency+100;
pairing_status = "paired";
events = table(disconnect_latency,reconnect_latency,pairing_status);
end
