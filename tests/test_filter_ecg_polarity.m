function tests = test_filter_ecg_polarity
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testEachSegmentKeepsOriginalPeaksOfEitherSign(testCase)
for dominant = [-1 1]
    [w,seg,eeg] = observations(100);
    w.peak_r = dominant*w.peak_r;
    fit = fit_physiology_alignment(w,6000,1);
    w.peak_r(41:52) = -dominant*0.9;
    w.delay_sec(41:52) = w.delay_sec(41:52)-0.100;
    [~,failure] = detect_physiology_interruptions(w,seg,eeg,[0 6000],fit);
    verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:TimingJump')
    [filtered,polarity] = filter_ecg_polarity(w);
    verifyEqual(testCase,polarity,dominant)
    expected = w;
    expected.status(41:52) = "polarity mismatch";
    verifyEqual(testCase,filtered,expected)
    fit = fit_physiology_alignment(filtered,6000,1);
    [~,failure] = detect_physiology_interruptions(filtered,seg,eeg,[0 6000],fit);
    verifyEmpty(testCase,failure)
    verifyEqual(testCase,fit.accepted_counts(3),88)
    verifyEqual(testCase,fit.offset_sec,0.44,'AbsTol',1e-10)
    verifyEqual(testCase,fit.drift_sec_per_sec,8e-6,'AbsTol',1e-12)
    % A real timing step between retained peaks still stops alignment.
    filtered.delay_sec(53:end) = filtered.delay_sec(53:end)+0.620;
    [~,failure] = detect_physiology_interruptions(filtered,seg,eeg,[0 6000],fit);
    verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:TimingJump')
end
end

function testVoteIgnoresEOGAndRejectedECGAndRechecksCoverage(testCase)
w = observations(60);
w.peak_r(17:end) = -0.8;
w.status(21:40) = "nearby ambiguity";
w.status(41:end) = "weak";
eye = w;
eye.pair(:) = "EOG_M2";
eye.status(:) = "accepted";
[filtered,polarity] = filter_ecg_polarity([w;eye]);
verifyEqual(testCase,polarity,1)
verifyEqual(testCase,filtered(61:end,:),eye)
verifyEqual(testCase,filtered(21:60,:),w(21:60,:))
verifyEqual(testCase,nnz(filtered.status=="polarity mismatch"),4)
verifyError(testCase,@()fit_physiology_alignment(filtered(1:20,:),1200,1), ...
    'fit_physiology_alignment:InsufficientCoverage')
end

function testWeakVotesLeaveExistingChecksInForce(testCase)
for n = [0 19 20 100]
    w = observations(n);
    w.peak_r(1:ceil(n/4)) = -0.6;
    if n == 19, w.peak_r(2:end) = 0.6; end
    [filtered,polarity] = filter_ecg_polarity(w);
    verifyEqual(testCase,polarity,0)
    verifyEqual(testCase,filtered,w)
end
verifyError(testCase,@()fit_physiology_alignment(filtered,6000,1), ...
    'fit_physiology_alignment:UnstablePolarity')
end

function testDeliveryNeverVotesAgain(testCase)
w = observations(100);
[before,polarity] = filter_ecg_polarity(w);
fit = fit_physiology_alignment(before,6000,1);
w.delay_sec(:) = 0;
w.peak_r(1:90) = -0.6;
after = filter_ecg_polarity(w,polarity);
verifyEqual(testCase,nnz(after.status=="polarity mismatch"),90)
verifyEqual(testCase,filter_ecg_polarity(w,0),w)
verifyError(testCase,@()verify_physiology_alignment(before,after,fit,6000,1), ...
    'verify_physiology_alignment:InsufficientEvidence')
end

function testUnsupportedGapsAfterExclusionNeedOtherEvidence(testCase)
[w,seg,eeg] = observations(500);
fit = fit_physiology_alignment(w,30000,1);
eye = w;
eye.pair(:) = "EOG_bipolar";
for idx = {26:36,200:246,490:500}
    raw = w;
    raw.peak_r(idx{1}) = -0.7;
    filtered = filter_ecg_polarity(raw);
    for mode = ["continuous","leading"]
        seg.trigger_mode = mode;
        [checks,failure] = detect_physiology_interruptions(filtered,seg,eeg,[0 30000],fit);
        if mode == "continuous"
            verifyEmpty(testCase,checks)
            verifyEmpty(testCase,failure)
        else
            verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:UnresolvedTiming')
            verifyEqual(testCase,checks.status(checks.is_failure),"coverage gap")
        end
        [~,failure] = detect_physiology_interruptions([filtered;eye],seg,eeg,[0 30000],fit);
        verifyEmpty(testCase,failure)
    end
end
% An unrelated ordinary gap in continuous mode keeps its existing policy.
seg.trigger_mode = "continuous";
w.peak_r(100) = -0.6;
w.status(200:246) = "bad signal";
[~,failure] = detect_physiology_interruptions(filter_ecg_polarity(w),seg,eeg,[0 30000],fit);
verifyEmpty(testCase,failure)
end

function [w,seg,eeg] = observations(n)
time_sec = (30:60:n*60)';
pair = repmat("ECG",n,1);
peak_r = 0.6*ones(n,1);
delay_sec = 0.44+8e-6*time_sec;
status = repmat("accepted",n,1);
w = table(time_sec,pair,delay_sec,peak_r,status);
seg = table(1,"leading",1500,'VariableNames',{'segment_index','trigger_mode','last_pair_sec'});
eeg.amplifier_interruptions = table();
end
