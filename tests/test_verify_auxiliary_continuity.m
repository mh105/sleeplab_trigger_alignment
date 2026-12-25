function tests = test_verify_auxiliary_continuity
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testNoOutagesOrNoEvidence(testCase)
[w,fit,g] = fixture();
verifyEmpty(testCase,verify_auxiliary_continuity(w,fit,table()))
[r,issue] = verify_auxiliary_continuity(w([],:),fit,g);
verifyEmpty(testCase,issue)
verifyEqual(testCase,r.status,"trigger only")
verifyEqual(testCase,r.matched_before,0)
verifyTrue(testCase,isnan(r.residual_change_sec))
end

function testLocalMediansAfterCorrectionAndDelivery(testCase)
[w,fit,g,after] = fixture();
for r = {verify_auxiliary_continuity(w,fit,g),verify_auxiliary_continuity(w,fit,g,after)}
    s = r{1};
    verifyEqual(testCase,s.status,"corroborated")
    verifyEqual(testCase,s.corroborating_pairs,"EOG_M2")
    verifyEqual(testCase,[s.matched_before s.matched_inside s.matched_after],[10 2 10])
    verifyEqual(testCase,s.residual_change_sec,-0.003,'AbsTol',1e-10)
end
end

function testMissingInsideAndSingleOutliersDoNotVeto(testCase)
[w,fit,g] = fixture();
w.status(11:12) = "weak";
w.delay_sec(14) = w.delay_sec(14)+.251;
verifyEqual(testCase,verify_auxiliary_continuity(w,fit,g).status,"corroborated")
w.status(11) = "accepted";
w.delay_sec(11) = w.delay_sec(11)-.251;
verifyEqual(testCase,verify_auxiliary_continuity(w,fit,g).status,"corroborated")
w.status(12) = "accepted"; % Two contradictory interior observations.
verifyEqual(testCase,verify_auxiliary_continuity(w,fit,g).status,"corroborated")
end

function testWeakUnstableAndDistantEvidenceLeaveTriggerCorrection(testCase)
[w,fit,g] = fixture();
w.delay_sec(13:end) = w.delay_sec(13)+.25;
for mode = ["few","polarity","scattered","distant","other segment"]
    q = w;
    switch mode
        case "few"
            q.status(13:18) = "ambiguous";
        case "polarity"
            q.peak_r(13:16) = -1;
        case "scattered"
            q.delay_sec(13:end) = q.delay_sec(13:end)+(1:10)'*.03;
        case "distant"
            q.time_sec(13:end) = q.time_sec(13:end)+600;
        case "other segment"
            q.segment(13:end) = 2;
    end
    [r,issue] = verify_auxiliary_continuity(q,fit,g);
    verifyEmpty(testCase,issue)
    verifyEqual(testCase,r.status,"trigger only")
end
end

function testSecondaryPairConfirmsOrContradicts(testCase)
[w,fit,g] = fixture();
ecg = w;
ecg.pair(:) = "ECG";
ecg.delay_sec = ecg.delay_sec+.020; % A fixed lead bias cancels.
q = w;
q.status(:) = "weak";
r = verify_auxiliary_continuity([q;ecg],fit,g);
verifyEqual(testCase,r.checked_pair,"ECG")
verifyEqual(testCase,r.status,"corroborated")
ecg.delay_sec(13:end) = ecg.delay_sec(13:end)-.251;
[r,issue] = verify_auxiliary_continuity([w;ecg],fit,g);
verifyEqual(testCase,issue.identifier,'verify_auxiliary_continuity:InconsistentTiming')
verifyEqual(testCase,r.status,"conflict")
verifyEqual(testCase,r.conflict_pair,"ECG")
verifyEqual(testCase,r.corroborating_pairs,"EOG_M2")
verifyEqual(testCase,r.residual_change_sec,-.254,'AbsTol',1e-10)
end

function testStableConflictInsideAndAfterGap(testCase)
[w,fit,g,after] = fixture();
w.delay_sec(11:12) = w.delay_sec(11:12)+.10;
verifyError(testCase,@()verify_auxiliary_continuity(w,fit,g), ...
    'verify_auxiliary_continuity:InconsistentTiming')
[w,fit,g] = fixture();
after.delay_sec(13:end) = after.delay_sec(13:end)-.013; % Change of -16 ms.
verifyError(testCase,@()verify_auxiliary_continuity(w,fit,g,after), ...
    'verify_auxiliary_continuity:InconsistentTiming')
after.peak_r(13:15) = -1; % Delivery no longer confirms 80% of this side.
r = verify_auxiliary_continuity(w,fit,g,after);
verifyEqual(testCase,r.status,"trigger only")
verifyEqual(testCase,r.matched_after,7)
after.segment(1) = 2;
verifyError(testCase,@()verify_auxiliary_continuity(w,fit,g,after), ...
    'verify_auxiliary_continuity:WindowMismatch')
end

function testMastoidCorroboratesWhenReferenceIsLocallyAbsent(testCase)
[eye,fit,g,after] = fixture();
eye.status(:) = "weak";
ecg = after;
ecg.pair(:) = "ECG";
mastoid = after;
mastoid.pair(:) = "Mastoid";
mastoid.peak_r(:) = -1;
delivered = [eye;ecg;mastoid];
before = delivered;
before.delay_sec = before.delay_sec+physiology_delay(fit,before.time_sec);
r = verify_auxiliary_continuity(before,fit,g,delivered);
verifyEqual(testCase,r.checked_pair,"Mastoid")
verifyEqual(testCase,r.corroborating_pairs,"Mastoid, ECG")
% Keep testing other pairs even if the highest-priority one agrees.
bad = delivered.pair=="ECG" & delivered.time_sec>=g.gap_end_sec;
delivered.delay_sec(bad) = .040;
[r,issue] = verify_auxiliary_continuity(before,fit,g,delivered);
verifyEqual(testCase,issue.identifier,'verify_auxiliary_continuity:InconsistentTiming')
verifyEqual(testCase,r.conflict_pair,"ECG")
end

function testDoNotBorrowAcrossAnotherOutage(testCase)
[w,fit,g] = fixture();
next = g;
next.gap_start_sec = 2400;
next.gap_end_sec = 2520;
w.delay_sec(w.time_sec>=2400) = w.delay_sec(w.time_sec>=2400)+.251;
r = verify_auxiliary_continuity(w,fit,[g;next]);
verifyEqual(testCase,r.check_end_sec(1),2400)
verifyEqual(testCase,r.check_start_sec(2),2250)
verifyEqual(testCase,r.status,["trigger only";"trigger only"])
fit.restarts = next;
fit.restarts.flat_start_sec = 2370;
fit.restarts.flat_end_sec = 2560;
fit.restarts.shift_sec = 0;
r = verify_auxiliary_continuity(w,fit,g);
verifyEqual(testCase,r.check_end_sec,2370)
verifyEqual(testCase,r.matched_after,2)
verifyEqual(testCase,r.status,"trigger only")
end

function [w,fit,g,after] = fixture()
fit = struct('reference',"EOG_M2",'offset_sec',-.31,'drift_sec_per_sec',4e-6);
g = table(1,2100,2250,'VariableNames',{'segment','gap_start_sec','gap_end_sec'});
side = (30:60:570)';
time_sec = [2100-flipud(side);2145;2205;2250+side];
segment = ones(22,1);
pair = repmat("EOG_M2",22,1);
delay_sec = .001-.003*(time_sec>=2250);
peak_r = ones(22,1);
status = repmat("accepted",22,1);
after = table(segment,time_sec,pair,delay_sec,peak_r,status);
w = after;
w.delay_sec = w.delay_sec+physiology_delay(fit,time_sec);
end
