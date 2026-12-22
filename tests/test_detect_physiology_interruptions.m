function tests = test_detect_physiology_interruptions
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testNoTimeLossWithGapDriftAndIsolatedSpuriousLags(testCase)
[w,seg,eeg] = recording();
w.status(43:58) = "bad signal";
w.delay_sec([12,84]) = -0.9;
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
verifyEmpty(testCase,failure)
gap = rows(rows.gap_sec>480,:);
verifyEqual(testCase,gap.gap_sec,1020)
verifyEqual(testCase,gap.step_sec,0,'AbsTol',1e-10)
verifyFalse(testCase,any(rows.is_failure))
end

function testPositiveStepAcrossGapWithNoMarkersSuggestsEDF(testCase)
[w,seg,eeg] = recording();
w.status(43:58) = "ambiguous";
w.delay_sec(51:end) = w.delay_sec(51:end)+0.020;
for mode = ["continuous","leading"]
    seg.trigger_mode = mode;
    [rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
    verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:TimingJump')
    jump = rows(rows.is_failure,:);
    verifyEqual(testCase,jump.step_sec,0.020,'AbsTol',1e-10)
    verifyEqual(testCase,[jump.before_sec,jump.after_sec],[2490 3510])
    verifyEqual(testCase,jump.n_per_side,8)
    verifyEqual(testCase,jump.amplifier_status,"absent")
    verifyEqual(testCase,jump.suspected_system,"EDF")
end
end

function testNegativeStepWithPairedMarkersSuggestsHD(testCase)
[w,seg,eeg] = recording();
seg.trigger_intercept_sec = 0.007;
seg.trigger_drift_sec_per_sec = 1e-5;
eeg.amplifier_interruptions = marker(seg,3000);
w.delay_sec(51:end) = w.delay_sec(51:end)-0.020;
w = w(w.time_sec>900 & w.time_sec<5400,:);
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[900 5400]);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:TimingJump')
jump = rows(rows.is_failure,:);
verifyEqual(testCase,jump.amplifier_status,"paired")
verifyEqual(testCase,jump.sign_suggests,"HD-EEG")
verifyEqual(testCase,jump.suspected_system,"HD-EEG")
verifyEqual(testCase,[jump.before_sec,jump.after_sec],[2970 3030])
end

function testConflictingModalitiesAndExactThreshold(testCase)
[w,seg,eeg] = recording();
w.delay_sec(51:end) = w.delay_sec(51:end)+0.015;
[~,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
verifyEmpty(testCase,failure)
w.delay_sec(51:end) = w.delay_sec(51:end)+0.005;
eye = w;
eye.pair(:) = "EOG_M2";
eye.delay_sec(51:end) = eye.delay_sec(51:end)-0.040;
[rows,~] = detect_physiology_interruptions([w;eye],seg,eeg,[0 6000]);
jump = rows(rows.is_failure,:);
verifyEqual(testCase,sort(jump.sign_suggests),["EDF";"HD-EEG"])
verifyEqual(testCase,jump.suspected_system,["uncertain";"uncertain"])
end

function testConflictingSignAndMarkersRemainUncertain(testCase)
[w,seg,eeg] = recording();
eeg.amplifier_interruptions = marker(seg,3000);
w.delay_sec(51:end) = w.delay_sec(51:end)+0.020;
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
jump = rows(rows.is_failure,:);
verifyEqual(testCase,jump.sign_suggests,"EDF")
verifyEqual(testCase,jump.marker_suggests,"HD-EEG")
verifyEqual(testCase,jump.amplifier_status,"paired")
verifyEqual(testCase,jump.suspected_system,"uncertain")
verifyTrue(testCase,contains(failure.message,'EDF'))
verifyTrue(testCase,contains(failure.message,'paired'))
eeg.amplifier_interruptions = marker(seg,1750);
w.delay_sec(51:end) = w.delay_sec(51:end)-0.040;
[rows,~] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
jump = rows(rows.is_failure,:);
verifyEqual(testCase,jump.amplifier_status,"absent")
verifyEqual(testCase,jump.marker_suggests,"EDF")
verifyEqual(testCase,jump.sign_suggests,"HD-EEG")
verifyEqual(testCase,jump.suspected_system,"uncertain")
end

function testMarkerAloneBlocksLeadingAndMissingReconnectIsUncertain(testCase)
[w,seg,eeg] = recording();
eeg.amplifier_interruptions = marker(seg,3000);
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
verifyEqual(testCase,rows.status(rows.is_failure),"amplifier marker")
verifyEqual(testCase,rows.before_sec(rows.is_failure),3000,'AbsTol',1e-10)
eeg.amplifier_interruptions.reconnect_latency = NaN;
eeg.amplifier_interruptions.pairing_status = "missing_reconnect";
w.delay_sec(51:end) = w.delay_sec(51:end)-0.020;
[rows,~] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
verifyEqual(testCase,rows.amplifier_status(rows.is_failure),"missing_reconnect")
verifyEqual(testCase,rows.suspected_system(rows.is_failure),"uncertain")
end

function testDisconnectInsideShortGapAfterLastPairStopsEvenWithGoodGlobalFit(testCase)
[w,seg,eeg] = recording();
seg.last_pair_sec = 1487;
w.peak_r = ones(height(w),1);
w = [w;w;w];
w.pair = repelem(["ECG";"EOG_M2";"EOG_bipolar"],100);
gap = abs(w.time_sec-3000)<180;
w.status(gap) = "bad signal";
w.delay_sec(gap) = NaN;
% A temporary signal dropout alone is allowed, as in sas_022.
[~,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
verifyEmpty(testCase,failure)
fit = fit_physiology_alignment(w,6000,1);
verifyEqual(testCase,numel(fit.support),3)
% The identical gap with a recorded disconnect must never be bridged.
eeg.amplifier_interruptions = marker(seg,3000);
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
verifyEqual(testCase,rows.status(rows.is_failure),"amplifier marker")
verifyGreaterThan(testCase,rows.before_sec(rows.is_failure),seg.last_pair_sec)
end

function testLeadingCoverageUsesAllPairsButComparesLikeWithLike(testCase)
[w,seg,eeg] = recording();
eog = w;
eog.pair(:) = "EOG_M2";
eog.delay_sec = eog.delay_sec+0.010;
w.status(35:67) = "weak";
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
verifyEqual(testCase,rows.status(rows.is_failure),"coverage gap")
[~,failure] = detect_physiology_interruptions([w;eog],seg,eeg,[0 6000]);
verifyEmpty(testCase,failure)
seg.trigger_mode = "continuous";
[~,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
verifyEmpty(testCase,failure)
end

function testLeadingSearchLimitAndTerminalEvidenceLoss(testCase)
[w,seg,eeg] = recording();
w.status(50:52) = "search limit";
[rows,~] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
verifyEqual(testCase,rows.status(rows.is_failure),"search loss")
w.status(50:52) = "accepted";
w.status(90:end) = "weak";
[rows,~] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
verifyEqual(testCase,rows.status(rows.is_failure),"coverage gap")
[~,failure] = detect_physiology_interruptions(w(1:89,:),seg,eeg,[0 5340]);
verifyEmpty(testCase,failure)
end

function testNoUsableWindowsStillReturnsDiagnostics(testCase)
[w,seg,eeg] = recording();
w.status(:) = "bad signal";
[rows,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000]);
verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
verifyEqual(testCase,rows.status,"coverage gap")
verifyEqual(testCase,rows.gap_sec,6000)
end

function [w,seg,eeg] = recording()
time_sec = (30:60:5999)';
pair = repmat("ECG",100,1);
delay_sec = 0.44+8.2e-6*time_sec;
status = repmat("accepted",100,1);
w = table(time_sec,pair,delay_sec,status);
seg = table(2,200001,3200001,6000,6000,"leading",'VariableNames', ...
    {'segment_index','eeg_start_sample','eeg_end_sample', ...
    'eeg_duration_sec','edf_duration_sec','trigger_mode'});
eeg.amplifier_interruptions = table();
end

function events = marker(seg,t)
[offset,rate] = hd_sample_map(seg,seg.edf_duration_sec);
disconnect_latency = round(seg.eeg_start_sample+offset+t*rate);
reconnect_latency = disconnect_latency+100;
pairing_status = "paired";
events = table(disconnect_latency,reconnect_latency,pairing_status);
end
