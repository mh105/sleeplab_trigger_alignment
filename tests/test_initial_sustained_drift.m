function tests = test_initial_sustained_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function [w,clock] = example(amount)
% Two unrelated intercepts with the same ordinary rate and initial ramp.
t = (30:60:6*3600)';
y = .28+t*2e-6+amount*min(t/3600,1);
a = table(t,y+.0002*sin(t/135),ones(size(t)),repmat("Mastoid",size(t)), ...
    repmat("accepted",size(t)),ones(size(t)), ...
    'VariableNames',{'time_sec','delay_sec','segment','pair','status','peak_r'});
b = a;
b.pair(:) = "EOG_M2";
b.delay_sec = y-.002+.0002*cos(t/107);
w = sortrows([a;b],'time_sec');
w.local_sec = w.time_sec;
clock = struct('start_sec',0,'duration_sec',21600,'usable_sec',[0 21600]);
end

function testBelowRapidThresholdBothDirections(testCase)
for delta = [.007 -.006]
    [w,c] = example(delta);
    verifyEmpty(testCase,detect_drift_zones(w))
    [z,r] = detect_sustained_drift(w,c);
    assertSize(testCase,z,[1 3])
    verifyEqual(testCase,z(1),0)
    verifyEqual(testCase,z(2),3600,'AbsTol',180)
    verifyEqual(testCase,z(3),delta,'AbsTol',.0005)
    verifyEqual(testCase,r.left_sec,0)
    verifyEqual(testCase,[r.pair r.witness],["Mastoid" "EOG_M2"])
    verifyLessThan(testCase,r.ramp_ms,min(r.step_ms,r.line_ms))
end
end

function testCombinedClockAndDelivery(testCase)
[w,c] = example(.007);
w.delay_sec = w.delay_sec+.007*min(1,max(0,(w.time_sec-180*60)/(48*60)));
f = fit_recording_drift(w,c,{},"continuous");
assertSize(testCase,f.zones,[2 3])
verifyEqual(testCase,f.zones(1,1),0)
verifyEqual(testCase,f.zones(2,1:2),[180 228]*60,'AbsTol',180)
verifyEqual(testCase,f.zones(:,3),[.007;.007],'AbsTol',.0006)
verifyEqual(testCase,f.offset_sec,.28,'AbsTol',.0006)
verifyEqual(testCase,f.drift_sec_per_sec,2e-6,'AbsTol',.08e-6)
after = w;
after.delay_sec = w.delay_sec-physiology_delay(f,w.time_sec);
after.status(after.time_sec<100) = "edge";
[report,issue] = verify_sustained_drift(w,after,f);
verifyEmpty(testCase,issue)
verifyEqual(testCase,report.status,repmat("verified",4,1))
end

function testNoPriorFlankExceptionAwayFromOrigin(testCase)
[w,c] = example(.007);
short = c; short.usable_sec(1) = 15;
verifyEmpty(testCase,detect_sustained_drift(w,short))
verifyEmpty(testCase,detect_sustained_drift(w(w.time_sec>300,:),c))
later = w; later.segment(:) = 2;
verifyEmpty(testCase,detect_sustained_drift(later,c))
verifyEmpty(testCase,detect_sustained_drift(w,c,[2100 2700 .009]))
c.restarts = table(2100,2700,2100,2700,'VariableNames', ...
    {'flat_start_sec','flat_end_sec','gap_start_sec','gap_end_sec'});
verifyEmpty(testCase,detect_sustained_drift(w,c))
end

function testNoChangeStepOrInsufficientEvidence(testCase)
[w,c] = example(0);
verifyEmpty(testCase,detect_sustained_drift(w,c))
verifyEmpty(testCase,detect_sustained_drift(example(.002),c))
w.delay_sec = w.delay_sec+.007*(w.time_sec>=35*60);
verifyEmpty(testCase,detect_sustained_drift(w,c))
[w,c] = example(.007);
verifyEmpty(testCase,detect_sustained_drift(w(w.pair=="Mastoid",:),c))
verifyEmpty(testCase,detect_sustained_drift(w(w.time_sec<65*60,:),c))
gap = w.time_sec>20*60 & w.time_sec<45*60;
verifyEmpty(testCase,detect_sustained_drift(w(~gap,:),c))
% A well-observed third scalp signal can veto the two rising leads.
other = example(0);
other = other(other.pair=="Mastoid",:);
other.pair(:) = "EOG_bipolar";
verifyEmpty(testCase,detect_sustained_drift([w;other],c))
end

function testPreferTwoScalpComparisonsAtStart(testCase)
[w,c] = example(.007);
w.pair(w.pair=="EOG_M2") = "EOG_bipolar";
ecg = example(.006);
ecg = ecg(ecg.pair=="Mastoid",:);
ecg.pair(:) = "ECG";
[~,r] = detect_sustained_drift([w;ecg],c);
verifyEqual(testCase,[r.pair r.witness],["Mastoid" "EOG_bipolar"])
% One scalp signal and ECG can still corroborate one another.
one = w(w.pair=="Mastoid",:);
[~,r] = detect_sustained_drift([one;ecg],c);
verifyEqual(testCase,[r.pair r.witness],["Mastoid" "ECG"])
ecg.delay_sec = ecg.delay_sec-.012*min(ecg.time_sec/3600,1);
verifyEmpty(testCase,detect_sustained_drift([one;ecg],c))
end

function testPreserveObservedOnsetAndLeadingMode(testCase)
[w,c] = example(.007);
f = fit_recording_drift(w,c,{},"leading");
verifyEmpty(testCase,f.zones)
w = example(0);
w.delay_sec = w.delay_sec+.007*min(1,max(0,(w.time_sec-30*60)/3600));
z = detect_sustained_drift(w,c);
assertSize(testCase,z,[1 3])
verifyEqual(testCase,z(1:2),[30 90]*60,'AbsTol',180)
end
