function tests = test_verify_edf_restarts
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testNoRestart(testCase)
[w,fit] = fixture();
[report,failure] = verify_edf_restarts(w,rmfield(fit,'restarts'));
verifyEmpty(testCase,report)
verifyEmpty(testCase,failure)
fit.restarts = fit.restarts([],:);
verifyEmpty(testCase,verify_edf_restarts(w,fit))
end

function testFlanksUseCombinedGapAndAdjacentSegments(testCase)
[w,fit,after] = fixture();
% These centers are inside the flatline, inside the trigger gap,
% outside 30 minutes, and in a nonadjacent segment respectively.
extra = w(1:4,:);
extra.time_sec = [2250;2980;200;3100];
extra.segment = [1;2;1;3];
extra.delay_sec(:) = 1;
s = verify_edf_restarts([w;extra],fit);
verifyEqual(testCase,s.status,"verified")
verifyEqual(testCase,[s.tested_before s.tested_after],[10 10])
verifyEqual(testCase,[s.nearest_before_sec s.nearest_after_sec],[30 30])
verifyEqual(testCase,s.residual_change_sec,-.003,'AbsTol',1e-10)
after.status(11:12) = "weak";
s = verify_edf_restarts(w,fit,after);
verifyEqual(testCase,[s.matched_before s.matched_after],[10 8])
verifyEqual(testCase,s.nearest_after_sec,150)
verifyEqual(testCase,[s.p95_before_sec s.p95_after_sec],[.001 .002],'AbsTol',1e-10)
end

function testSparseOrDistantEvidence(testCase)
[w,fit] = fixture();
w.status(1:5) = "weak";
s = verify_edf_restarts(w,fit);
verifyEqual(testCase,s.matched_before,5)
bad = w;
bad.status(6) = "weak";
[r,issue] = verify_edf_restarts(bad,fit);
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:RestartEvidence')
verifyEqual(testCase,r.status,"insufficient coverage")
w.time_sec(11:20) = w.time_sec(11:20)+600;
[r,issue] = verify_edf_restarts(w,fit);
verifyNotEmpty(testCase,issue)
verifyEqual(testCase,r.nearest_after_sec,630)
end

function testPolarityMustBeConsistentOnEachSide(testCase)
[w,fit] = fixture();
w.peak_r(11:end) = -1;
r = verify_edf_restarts(w,fit);
verifyEqual(testCase,r.status,"verified")
w.peak_r(11:14) = 1;
[r,issue] = verify_edf_restarts(w,fit);
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:RestartEvidence')
verifyEqual(testCase,r.status,"inconsistent local peak polarity")
end

function testDeliveryNeedsSameWindowsAndSign(testCase)
[w,fit,after] = fixture();
w.status(1) = "weak";
after.peak_r(2:3) = -1;
[r,issue] = verify_edf_restarts(w,fit,after);
verifyNotEmpty(testCase,issue)
verifyEqual(testCase,[r.matched_before r.tested_before],[7 9])
for key = ["time_sec","pair","segment"]
    bad = after;
    if key=="pair"
        bad.pair(4) = "EOG_M2";
    else
        bad.(key)(4) = bad.(key)(4)+1;
    end
    verifyError(testCase,@()verify_edf_restarts(w,fit,bad), ...
        'fit_physiology_alignment:RestartEvidence')
end
end

function testResidualPeakAndMedianDifference(testCase)
[w,fit,after] = fixture();
w.delay_sec(1) = w.delay_sec(1)+.016;
[r,issue] = verify_edf_restarts(w,fit);
verifyNotEmpty(testCase,issue)
verifyGreaterThan(testCase,r.p95_before_sec,.015)
after.delay_sec(1:10) = .009;
after.delay_sec(11:20) = -.009;
[r,issue] = verify_edf_restarts(w,fit,after);
verifyNotEmpty(testCase,issue)
verifyEqual(testCase,r.status,"residual change exceeds 15 ms")
end

function testOnlyStableSecondaryChangeVetoes(testCase)
[w,fit] = fixture();
eye = w;
eye.pair(:) = "EOG_M2";
eye.delay_sec = eye.delay_sec+.020;
s = verify_edf_restarts([w;eye],fit);
verifyEqual(testCase,s.status,"verified")
eye.delay_sec(11:20) = eye.delay_sec(11:20)+.030;
[r,issue] = verify_edf_restarts([w;eye],fit);
verifyNotEmpty(testCase,issue)
verifyEqual(testCase,r.conflict_pair,"EOG_M2")
eye.status(11:16) = "weak";
[~,issue] = verify_edf_restarts([w;eye],fit);
verifyEmpty(testCase,issue)
end

function testMastoidReferenceAndSecondaryVeto(testCase)
[ecg,fit,after] = fixture();
mastoid = ecg;
mastoid.pair(:) = "Mastoid";
delivered = after;
delivered.pair(:) = "Mastoid";
fit.reference = "Mastoid";
r = verify_edf_restarts([ecg;mastoid],fit,[after;delivered]);
verifyEqual(testCase,r.status,"verified")
verifyEqual(testCase,r.reference,"Mastoid")
verifyEqual(testCase,[r.matched_before r.matched_after],[10 10])
fit.reference = "ECG";
delivered.delay_sec(11:end) = .040;
[r,issue] = verify_edf_restarts([ecg;mastoid],fit,[after;delivered]);
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:RestartEvidence')
verifyEqual(testCase,r.conflict_pair,"Mastoid")
end

function testCheckEveryRestart(testCase)
[w,fit] = fixture();
z = w;
z.segment = z.segment+1;
z.time_sec = z.time_sec+4100;
z.delay_sec = z.delay_sec+fit.drift_sec_per_sec*4100+fit.restarts.shift_sec;
r = fit.restarts;
r{1,1:2} = r{1,1:2}+1;
r{1,3:6} = r{1,3:6}+4100;
fit.restarts = [fit.restarts;r];
z.status(11:20) = "weak";
[report,issue] = verify_edf_restarts([w;z],fit);
verifyNotEmpty(testCase,issue)
verifyEqual(testCase,report.status,["verified";"insufficient coverage"])
verifyEqual(testCase,report.matched_after,[10;0])
end

function [w,fit,after] = fixture()
fit = struct('reference',"ECG",'offset_sec',-.275,'drift_sec_per_sec',8e-6);
fit.restarts = table(1,2,2200,2960,2400,3000,-.056,'VariableNames', ...
    {'before_segment','after_segment','flat_start_sec','flat_end_sec', ...
    'gap_start_sec','gap_end_sec','shift_sec'});
distance = (30:60:570)';
time_sec = [2200-flipud(distance);3000+distance];
segment = 1+(time_sec>=3000);
pair = repmat("ECG",20,1);
peak_r = ones(20,1);
status = repmat("accepted",20,1);
delay_sec = .001-.003*(segment==2);
after = table(segment,time_sec,pair,delay_sec,peak_r,status);
w = after;
w.delay_sec = w.delay_sec+physiology_delay(fit,time_sec);
end
