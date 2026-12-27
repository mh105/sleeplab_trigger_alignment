function tests = test_verify_sustained_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testNoSustainedZones(testCase)
for fit = {struct(),struct('sustained',table())}
    [r,issue] = verify_sustained_drift([],[],fit{1});
    verifyEmpty(testCase,r)
    verifyEmpty(testCase,issue)
end
end

function testBothDirectionsAndPositionBias(testCase)
for delta = [-7.5 7.5]
    [before,after,fit] = example(delta);
    % Short losses are acceptable. The ECG shift on turning is present
    % before and after resampling and must not become a clock adjustment.
    after.status(after.time_sec>=190*60 & after.time_sec<194*60) = "bad signal";
    [r,issue] = verify_sustained_drift(before,after,fit);
    verifyEmpty(testCase,issue)
    verifyEqual(testCase,r.pair,["Mastoid";"ECG"])
    verifyEqual(testCase,r.tested_inside,[50;50])
    verifyEqual(testCase,r.matched_inside,[46;46])
    verifyLessThan(testCase,max(r.max_p95_ms),1)
    verifyTrue(testCase,all(r.status=="verified"))
end
end

function testMissingRampBelowOrdinaryTolerance(testCase)
for delta = [-7.5 7.5]
    [before,after,fit] = example(delta);
    % Leave out the ramp and split its timing error between both flanks.
    ramp = min(1,max(0,(before.time_sec/60-180)/50));
    after.delay_sec = after.delay_sec+delta/1000*(ramp-.5);
    [r,issue] = verify_sustained_drift(before,after,fit);
    verifyLessThan(testCase,max(r.max_p95_ms),5)
    verifyEqual(testCase,issue.identifier,'verify_sustained_drift:ResidualChange')
    verifyEqual(testCase,r.flank_error_ms,[delta;delta],'AbsTol',1)
end
end

function testLostWitnessOrWrongGrid(testCase)
[before,after,fit] = example(7.5);
ecg = after.pair=="ECG";
for span = {after.time_sec<180*60,after.time_sec>=180*60 & after.time_sec<230*60, ...
        after.time_sec>=230*60}
    bad = after;
    bad.peak_r(ecg & span{1}) = -bad.peak_r(ecg & span{1});
    [r,issue] = verify_sustained_drift(before,bad,fit);
    verifyEqual(testCase,issue.identifier,'verify_sustained_drift:InsufficientEvidence')
    verifyEqual(testCase,r.status,["verified";"insufficient evidence"])
end
after.segment(ecg) = 1;
verifyError(testCase,@()verify_sustained_drift(before,after,fit), ...
    'verify_sustained_drift:WindowMismatch')
end

function testMissingInteriorAndLocalizedError(testCase)
[before,after,fit] = example(7.5);
% 50 of 60 minutes remain on the left, all too far from the onset.
far = after;
far.status(far.time_sec>=170*60 & far.time_sec<180*60) = "bad signal";
verifyError(testCase,@()verify_sustained_drift(before,far,fit), ...
    'verify_sustained_drift:InsufficientEvidence')
gap = after.time_sec>=193*60 & after.time_sec<219*60;
before.status(gap) = "bad signal";
verifyError(testCase,@()verify_sustained_drift(before,after,fit), ...
    'verify_sustained_drift:InsufficientEvidence')
before.status(gap) = "accepted";
after.delay_sec(gap) = after.delay_sec(gap)+.020;
verifyError(testCase,@()verify_sustained_drift(before,after,fit), ...
    'verify_sustained_drift:ResidualDelay')
end

function [before,after,fit] = example(delta)
fit = struct('offset_sec',.289,'drift_sec_per_sec',.4e-6, ...
    'zones',[180*60 230*60 delta/1000]);
fit.sustained = table(2,180*60,230*60,delta,"Mastoid","ECG",120*60,290*60, ...
    'VariableNames',{'segment','start_sec','end_sec','change_ms','pair','witness','left_sec','right_sec'});
time_sec = repelem((120.5:289.5)'*60,2);
segment = repmat(2,size(time_sec));
pair = repmat(["Mastoid";"ECG"],numel(time_sec)/2,1);
status = repmat("accepted",size(time_sec));
peak_r = .4*(2*(pair=="ECG")-1);
bias = (pair=="ECG").*(.017-.011*(time_sec>229*60));
delay_sec = physiology_delay(fit,time_sec)+bias+.002*sin(time_sec/51);
before = table(time_sec,segment,pair,status,peak_r,delay_sec);
after = before;
after.delay_sec = delay_sec-physiology_delay(fit,time_sec)+.0004*cos(time_sec/47);
end
