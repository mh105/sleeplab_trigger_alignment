function tests = test_verify_drift_zone
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testNoisyBeatsAndLocalClipping(testCase)
[before,after,zone] = fixture(1,54,.0095);
% Both passes lose a short clipped interval after the change. Pulse times
% can differ slightly when filtering support changes at the ends.
after.time_sec = after.time_sec+0.0002;
before.status(before.time_sec>=370 & before.time_sec<389) = "bad signal";
after(after.time_sec>=370 & after.time_sec<389,:) = [];
after.delay_sec(abs(after.time_sec-400)<0.1) = -0.045;
[s,failure] = verify_drift_zone(before,after(end:-1:1,:),zone,.25);
verifyEmpty(testCase,failure)
verifyEqual(testCase,s.region,["before";"onset";"interior";"end";"after"])
verifyEqual(testCase,s.tested,s.matched)
verifyTrue(testCase,all(s.status=="verified"))
end

function testShortWindowsAndDeceleration(testCase)
for width = [10 20]
    [before,after,zone] = fixture(width,300,-.048);
    [summary,failure] = verify_drift_zone(before,after,zone,width);
    verifyEmpty(testCase,failure)
    verifyTrue(testCase,all(summary.status=="verified"))
    % Even the centers inside the zone cannot count if they straddle it.
    verifyEqual(testCase,summary.matched(3),300/width-1)
end
end

function testRejectUnsupportedTransitions(testCase)
[before,after,zone] = fixture(1,120,.05);
t = before.time_sec;
for missing = {abs(t-300)<31, abs(t-420)<31, abs(t-360)<36, t<300, t>420}
    [s,failure] = verify_drift_zone(before,after(~missing{1},:),zone,.25);
    verifyEqual(testCase,failure.identifier,'verify_drift_zone:InsufficientEvidence')
    verifyTrue(testCase,any(s.status=="insufficient evidence"))
end
% New observations, even at identical times, cannot restore lost support.
before.status(t>325 & t<395) = "rejected";
verifyError(testCase,@()verify_drift_zone(before,after,zone,.25), ...
    'verify_drift_zone:InsufficientEvidence')
end

function testMastoidNeedsItsOwnRemeasuredWindows(testCase)
[before,after,zone] = fixture(10,300,.048);
before.pair = repmat("Mastoid",height(before),1);
after.pair = before.pair;
[~,failure] = verify_drift_zone(before,after,zone,10);
verifyEmpty(testCase,failure)
% Equal delays and signs from the other Lm-Rm comparison do not count.
after.pair(after.time_sec>300 & after.time_sec<600) = "ECG";
[~,failure] = verify_drift_zone(before,after,zone,10);
verifyEqual(testCase,failure.identifier,'verify_drift_zone:InsufficientEvidence')
end

function testRequireSameTimesAndPolarity(testCase)
[before,after,zone] = fixture(1,60,.05);
changed = after;
changed.peak_r(changed.time_sec>330) = 1;
shifted = after;
shifted.time_sec = shifted.time_sec+0.02;
for candidate = {changed,shifted,after([],:)}
    [~,failure] = verify_drift_zone(before,candidate{1},zone,.25);
    verifyEqual(testCase,failure.identifier,'verify_drift_zone:InsufficientEvidence')
end
end

function testDetectResidualAtOneBoundary(testCase)
[before,after,zone] = fixture(1,300,-.05);
% Fewer than 5 percent of all measurements fail, confined to the onset.
after.delay_sec(abs(after.time_sec-300)<6) = -.029;
[s,failure] = verify_drift_zone(before,after,zone,.25);
verifyEqual(testCase,failure.identifier,'verify_drift_zone:ResidualDelay')
verifyEqual(testCase,s.status(2),"residual delay")
end

function testDetectSmallUncorrectedRamp(testCase)
[before,after,zone] = fixture(1,54,.0095);
after.delay_sec = before.delay_sec-0.65-.005;
[s,failure] = verify_drift_zone(before,after,zone,.25);
verifyLessThan(testCase,max(s.p95_abs_sec),.015)
verifyEqual(testCase,failure.identifier,'verify_drift_zone:ResidualChange')
end

function testFrozenECGExpectationOnInteriorRapidChanges(testCase)
for width = [.25 10 20]
    [before,after,z] = fixture(max(width,1),300,.040);
    if width>1
        before.pair = repmat("ECG",height(before),1);
        after.pair = before.pair;
    else
        after.time_sec = after.time_sec+.0002;
    end
    for bias = [.012 -.016]
        after.delay_sec(:) = bias;
        [~,issue] = verify_drift_zone(before,after,z,width);
        verifyEqual(testCase,issue.identifier,'verify_drift_zone:ResidualDelay')
        [r,issue,ok] = verify_drift_zone(before,after,z,width,false,0,bias);
        verifyEmpty(testCase,issue)
        verifyEqual(testCase,r.expected_bias_ms,1000*bias*ones(5,1))
        verifyEqual(testCase,ok.raw_delay_sec,after.delay_sec)
        verifyEqual(testCase,ok.delay_sec,zeros(height(ok),1))
        % A 7 ms missed change still violates the raw flank limit.
        after.delay_sec = bias+.007*min(1,max(0,(after.time_sec-z(1))/300));
        [~,issue] = verify_drift_zone(before,after,z,width,false,0,bias);
        verifyEqual(testCase,issue.identifier,'verify_drift_zone:ResidualChange')
    end
end
before.pair(:) = "Mastoid";
verifyError(testCase,@()verify_drift_zone(before,after,z,width,false,0,bias), ...
    'verify_drift_zone:InvalidBias')
end

function [before,after,zone] = fixture(spacing,duration,delta)
zone = [300,300+duration,delta];
time_sec = (0:spacing:zone(2)+300)';
delay_sec = .65+delta*min(1,max(0,(time_sec-zone(1))/duration));
peak_r = -.87*ones(size(time_sec));
status = repmat("accepted",size(time_sec));
before = table(time_sec,delay_sec,peak_r,status);
after = before;
after.delay_sec = .0025*sin(time_sec);
end
