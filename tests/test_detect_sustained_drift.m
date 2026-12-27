function tests = test_detect_sustained_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function [w,clock] = sample(change)
t = (30:60:6*3600)';
y = 0.3+t*8e-6+change*min(1,max(0,(t-9000)/3000));
a = table(t,y+0.0004*sin(t/157),ones(size(t)),repmat("Mastoid",size(t)), ...
    repmat("accepted",size(t)),ones(size(t)), ...
    'VariableNames',{'time_sec','delay_sec','segment','pair','status','peak_r'});
b = a;
b.pair(:) = "EOG_M2";
b.delay_sec = y-0.003+0.0005*cos(t/130);
w = [a;b];
clock = struct('start_sec',0,'duration_sec',21600,'usable_sec',[0 21600]);
end

function testPositiveAndNegative(testCase)
for inc = [.006 -.007]
    [w,clock] = sample(inc);
    verifyEmpty(testCase,detect_drift_zones(w))
    [zones,report] = detect_sustained_drift(w,clock,[]);
    verifySize(testCase,zones,[1 3])
    verifyEqual(testCase,zones(1:2),[9000 12000],'AbsTol',240)
    verifyEqual(testCase,zones(3),inc,'AbsTol',0.0007)
    verifyEqual(testCase,report.pair,"Mastoid")
    verifyEqual(testCase,report.witness,"EOG_M2")
    verifyLessThan(testCase,report.ramp_ms,min(report.line_ms,report.step_ms))
end
end

function testLoneECGOrDisagreeingScalp(testCase)
[w,clock] = sample(.007);
w.pair(w.pair=="EOG_M2") = "ECG";
verifySize(testCase,detect_sustained_drift(w,clock),[1 3])
verifyEmpty(testCase,detect_sustained_drift(w(w.pair=="ECG",:),clock))
[flat,~] = sample(0);
w.delay_sec(w.pair=="Mastoid") = flat.delay_sec(flat.pair=="Mastoid");
verifyEmpty(testCase,detect_sustained_drift(w,clock))
end

function testUndecidedECGCannotConfirmLocalRamp(testCase)
[w,c] = sample(.006);
ecg = w.pair=="EOG_M2";
w.pair(ecg) = "ECG";
% Both witnesses show the 6 ms change, but only the central four hours
% have a consistent ECG sign. The whole six-hour vote is inconclusive.
w.peak_r(ecg & (w.time_sec<3000 | w.time_sec>18600)) = -1;
[w,vote] = filter_ecg_polarity(w);
verifyEqual(testCase,vote,0)
verifyEmpty(testCase,detect_sustained_drift(w,c))
% Cropping the scan to the consistent stretch must not revive ECG.
c.usable_sec = [3000 18600];
verifyEmpty(testCase,detect_sustained_drift(w,c))
c.ecg_polarity = vote;
verifyEmpty(testCase,detect_sustained_drift(w,c))
% A second scalp signal can still establish this change independently.
eye = w(ecg,:);
eye.pair(:) = "EOG_M2";
eye.peak_r(:) = 1;
[~,r] = detect_sustained_drift([w;eye],c);
verifyEqual(testCase,[r.pair r.witness],["Mastoid" "EOG_M2"])
end

function testFrozenSegmentVotes(testCase)
[w,c] = sample(0);
ecg = w.pair=="EOG_M2";
w.pair(ecg) = "ECG";
w.delay_sec = .28+w.time_sec*2e-6+.007*min(1,w.time_sec/3600) ...
    -.007*max(0,1-(c.duration_sec-w.time_sec)/3600);
w.segment(w.time_sec>=10800) = 2;
c.start_sec = [0;10800];
w.peak_r(ecg & w.segment==2) = -1;
c.ecg_polarity = [0;-1];
[~,r] = detect_sustained_drift(w,c);
verifyEqual(testCase,r.segment,2)
verifyEqual(testCase,r.witness,"ECG")
c.ecg_polarity = [1;1]; % Last segment has only the opposite sign.
[~,r] = detect_sustained_drift(w,c);
verifyEqual(testCase,r.segment,1)
verifyEqual(testCase,r.witness,"ECG")
end

function testRejectLineJumpAndOutliers(testCase)
[w,clock] = sample(0);
verifyEmpty(testCase,detect_sustained_drift(w,clock))
w.delay_sec = w.delay_sec + .012*(w.time_sec>10500);
verifyEmpty(testCase,detect_sustained_drift(w,clock))
w.delay_sec(w.time_sec==10530) = .80;
verifyEmpty(testCase,detect_sustained_drift(w,clock))
end

function testThirdScalpDisagrees(testCase)
[w,c] = sample(.007);
flat = sample(0);
eye = flat(flat.pair=="EOG_M2",:);
eye.pair(:) = "EOG_bipolar";
verifyEmpty(testCase,detect_sustained_drift([w;eye],c))
eye.status(:) = "weak";
verifySize(testCase,detect_sustained_drift([w;eye],c),[1 3])
end

function testSubthresholdElevenMinutes(testCase)
[w,c] = sample(0);
t = w.time_sec;
w.delay_sec = .3+t*8e-6+.006*min(1,max(0,(t-10200)/660));
verifyEmpty(testCase,detect_drift_zones(w))
z = detect_sustained_drift(w,c);
verifySize(testCase,z,[1 3])
verifyEqual(testCase,z(3),.006,'AbsTol',.0005)
end

function testBreaks(testCase)
[w,c] = sample(.007);
verifyEmpty(testCase,detect_sustained_drift(w,c,[9600 11400 0.01]))
r = table(9650,11400,9600,11350,'VariableNames', ...
    {'flat_start_sec','flat_end_sec','gap_start_sec','gap_end_sec'});
clock = c; clock.restarts = r;
verifyEmpty(testCase,detect_sustained_drift(w,clock))
w.status(w.time_sec>=9600 & w.time_sec<=11400) = "bad signal";
verifyEmpty(testCase,detect_sustained_drift(w,c))
w.segment(w.time_sec>10500) = 2;
verifyEmpty(testCase,detect_sustained_drift(w,c))
end
