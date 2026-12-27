function tests = test_terminal_sustained_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function [w,c] = example(delta)
% A final hour at a different rate. A fractional endpoint exercises
% conversion between the reverse search and the forward EDF clock.
stop = 21600.125;
c = struct('start_sec',0,'duration_sec',stop,'usable_sec',[0 stop]);
t = (stop-30:-60:0)';
y = .27+t*2e-6+delta*max(0,1-(stop-t)/3600);
a = table(t,y+.0002*sin((stop-t)/135),ones(size(t)),repmat("Mastoid",size(t)), ...
    repmat("accepted",size(t)),ones(size(t)), ...
    'VariableNames',{'time_sec','delay_sec','segment','pair','status','peak_r'});
b = a;
b.pair(:) = "EOG_M2";
b.delay_sec = y-.002+.0002*cos((stop-t)/107);
w = sortrows([a;b],'time_sec');
w.local_sec = w.time_sec;
end

function testFinalChangeBelowRapidThreshold(testCase)
for delta = [.007 -.006]
    [w,c] = example(delta);
    verifyEmpty(testCase,detect_drift_zones(w))
    [z,r] = detect_sustained_drift(w,c);
    assertSize(testCase,z,[1 3])
    verifyEqual(testCase,z(1),c.duration_sec-3600,'AbsTol',180)
    verifyEqual(testCase,z(2),c.duration_sec)
    verifyEqual(testCase,z(3),delta,'AbsTol',.0005)
    verifyEqual(testCase,r.right_sec,c.duration_sec)
    verifyEqual(testCase,r.left_sec,c.duration_sec-150*60)
    verifyEqual(testCase,[r.pair r.witness],["Mastoid" "EOG_M2"])
    verifyEqual(testCase,r.extra_ppm,1e6*z(3)/diff(z(1:2)),'AbsTol',1e-10)
    verifyLessThan(testCase,r.ramp_ms,min(r.step_ms,r.line_ms))
end
end

function testRequiresActualEndAndUninterruptedEvidence(testCase)
[w,c] = example(.007);
stop = c.duration_sec;
short = c; short.usable_sec(2) = stop-15;
verifyEmpty(testCase,detect_sustained_drift(w,short))
verifyEmpty(testCase,detect_sustained_drift(w(w.time_sec<stop-300,:),c))
verifyEmpty(testCase,detect_sustained_drift(w,c,[stop-3600 stop .007]))
gap = stop-[2700 2100];
verifyEmpty(testCase,detect_sustained_drift(w,c,[gap .009]))
restart = c;
restart.restarts = table(gap(1),gap(2),gap(1),gap(2),'VariableNames', ...
    {'flat_start_sec','flat_end_sec','gap_start_sec','gap_end_sec'});
verifyEmpty(testCase,detect_sustained_drift(w,restart))
w.segment(w.time_sec>=stop-2400) = 2;
c.start_sec(2) = stop-2400;
verifyEmpty(testCase,detect_sustained_drift(w,c))
% A sufficiently long last segment does qualify.
w.segment(w.time_sec>=stop-7200) = 2;
c.start_sec(2) = stop-7200;
[z,r] = detect_sustained_drift(w,c);
assertSize(testCase,z,[1 3])
verifyEqual(testCase,r.segment,2)
verifyGreaterThanOrEqual(testCase,r.left_sec,c.start_sec(2))
end

function testRequireRampAndCorroboration(testCase)
[w,c] = example(0);
verifyEmpty(testCase,detect_sustained_drift(w,c))
verifyEmpty(testCase,detect_sustained_drift(example(.002),c))
w.delay_sec = w.delay_sec+.007*(w.time_sec>c.duration_sec-1800);
verifyEmpty(testCase,detect_sustained_drift(w,c))
w = example(.007);
verifyEmpty(testCase,detect_sustained_drift(w(w.pair=="Mastoid",:),c))
other = example(0);
other = other(other.pair=="Mastoid",:);
other.pair(:) = "EOG_bipolar";
verifyEmpty(testCase,detect_sustained_drift([w;other],c))
f = fit_recording_drift(w,c,{},"leading");
verifyEmpty(testCase,f.zones)
end

function testBothEdgesAndDelivery(testCase)
[w,c] = example(-.007);
w.delay_sec = w.delay_sec+.007*min(1,w.time_sec/3600);
fit = fit_recording_drift(w,c,{},"continuous");
assertSize(testCase,fit.zones,[2 3])
verifyEqual(testCase,fit.zones(1,1),0)
verifyEqual(testCase,fit.zones(2,2),c.duration_sec)
verifyEqual(testCase,fit.zones(:,3),[.007;-.007],'AbsTol',.0006)
verifyEqual(testCase,fit.offset_sec,.27,'AbsTol',.0006)
verifyEqual(testCase,fit.drift_sec_per_sec,2e-6,'AbsTol',.08e-6)
after = w;
after.delay_sec = w.delay_sec-physiology_delay(fit,w.time_sec);
after.status(w.time_sec>c.duration_sec-60) = "edge";
[r,issue] = verify_sustained_drift(w,after,fit);
verifyEmpty(testCase,issue)
verifyEqual(testCase,r.status,repmat("verified",4,1))
verifyEqual(testCase,r.tested_after(3:4),[0;0])
verifyEqual(testCase,r.matched_after(3:4),[0;0])
verifyEqual(testCase,r.matched_inside(3:4),r.tested_inside(3:4)-1)
verifyGreaterThan(testCase,min(r.matched_before(3:4)),5)
end

function testLostFinalWitnessAndSignedDeliveryError(testCase)
for delta = [.006 -.006]
    [w,c] = example(delta);
    fit = fit_recording_drift(w,c,{},"continuous");
    assertSize(testCase,fit.zones,[1 3])
    after = w;
    after.delay_sec = w.delay_sec-physiology_delay(fit,w.time_sec);
    bad = after;
    bad.status(w.pair=="EOG_M2" & w.time_sec>=c.duration_sec-7*60) = "weak";
    [r,issue] = verify_sustained_drift(w,bad,fit);
    verifyEqual(testCase,issue.identifier,'verify_sustained_drift:InsufficientEvidence')
    verifyEqual(testCase,r.status,["verified";"insufficient evidence"])
    interval = sprintf('%.1f to %.1f EDF s',r.start_sec(2),r.end_sec(2));
    verifySubstring(testCase,issue.message,[interval ', EOG_M2'])
    % A missing ramp can satisfy 15 ms while the signed change is wrong.
    bad = after;
    bad.delay_sec = bad.delay_sec+delta*(max(0,1-(c.duration_sec-w.time_sec)/3600)-.5);
    [r,issue] = verify_sustained_drift(w,bad,fit);
    verifyEqual(testCase,issue.identifier,'verify_sustained_drift:ResidualChange')
    verifySubstring(testCase,issue.message,[interval ', Mastoid'])
    verifyEqual(testCase,sign(r.flank_error_ms),[1;1]*sign(delta))
end
end
