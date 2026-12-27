function tests = test_iterative_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function [w,clock] = fixture(changes)
% Two independent measurements, with a constant difference between them.
t = (30:60:540*60)';
clock = struct('start_sec',0,'duration_sec',540*60,'usable_sec',[0 540*60]);
timing = struct('offset_sec',-.4,'drift_sec_per_sec',-1.6e-6, ...
    'zones',changes.*[60 60 .001]);
y = physiology_delay(timing,t);
a = table(t,y+.00022*sin(t/144),ones(size(t)),repmat("Mastoid",size(t)), ...
    repmat("accepted",size(t)),ones(size(t)), ...
    'VariableNames',{'time_sec','delay_sec','segment','pair','status','peak_r'});
b = a;
b.pair(:) = "EOG_M2";
b.delay_sec = y-.001+.00024*cos(t/135);
w = sortrows([a;b],'time_sec');
w.local_sec = w.time_sec;
end

function check_model(testCase,fit,expected)
assertSize(testCase,fit.zones,size(expected))
verifyEqual(testCase,fit.zones(:,1:2),expected(:,1:2)*60,'AbsTol',120)
verifyEqual(testCase,fit.zones(:,3),expected(:,3)/1000,'AbsTol',.0006)
verifyEqual(testCase,fit.offset_sec,-.4,'AbsTol',.0007)
verifyEqual(testCase,fit.drift_sec_per_sec,-1.6e-6,'AbsTol',.08e-6)
verifyEqual(testCase,fit.sustained.pair,repmat("Mastoid",size(expected,1),1))
verifyEqual(testCase,fit.sustained.witness,repmat("EOG_M2",size(expected,1),1))
end

function testLongChangeAtEitherBoundary(testCase)
for example = {[66 156 15;385 540 30], [0 155 -30;384 474 -15]}
    expected = example{1};
    [w,c] = fixture(expected);
    f = fit_recording_drift(w,c,{},"continuous");
    check_model(testCase,f,expected)
    verifyGreaterThan(testCase,max(f.sustained.search_pass),1)
    % Apply each signed increment once, on the original clock.
    after = w;
    after.delay_sec = after.delay_sec-physiology_delay(f,w.time_sec);
    verifyLessThan(testCase,max(abs(after.delay_sec)),.003)
    [report,issue] = verify_sustained_drift(w,after,f);
    verifyEmpty(testCase,issue)
    verifyEqual(testCase,report.status,repmat("verified",4,1))
end
end

function testExtendedSearchBeyondThreeHours(testCase)
% A slow change can start before the first pulse, cross the interior, or
% persist until the last pulse. Retain both independent witnesses.
for example = {[0 208 -18.65], [150 390 -24], [332 540 18.65]}
    expected = example{1};
    [w,c] = fixture(expected);
    [z,r] = detect_sustained_drift(w,c,[],true);
    assertSize(testCase,z,[1 3])
    verifyEqual(testCase,z(1:2),expected(1:2)*60,'AbsTol',120)
    verifyEqual(testCase,z(3),expected(3)/1000,'AbsTol',.0006)
    verifyEqual(testCase,[r.pair r.witness],["Mastoid" "EOG_M2"])
    verifyEmpty(testCase,detect_sustained_drift(w(w.pair=="Mastoid",:),c,[],true))
end
end

function testFailedClockReopensInteriorSearch(testCase)
% Neither change needs to touch an endpoint. The long negative change
% obscures a shorter positive one until its contribution is removed.
expected = [60 120 12;260 410 -40];
[w,c] = fixture(expected);
verifyEmpty(testCase,detect_sustained_drift(w,c))
f = fit_recording_drift(w,c,{},"continuous");
check_model(testCase,f,expected)
verifyTrue(testCase,any(f.sustained.extended))
verifyGreaterThan(testCase,f.sustained.search_pass(1),f.sustained.search_pass(2))
end

function testRefineContaminatedFlank(testCase)
for example = {[120 162 7;212 264 -6], [65 130 -14;180 230 12;390 540 -30]}
    expected = example{1};
    [w,c] = fixture(expected);
    f = fit_recording_drift(w,c,{},"continuous");
    check_model(testCase,f,expected)
end
end

function testNoRescueWithoutCorroboration(testCase)
[w,c] = fixture([220 370 36]);
single = w(w.pair=="Mastoid",:);
verifyEmpty(testCase,detect_sustained_drift(single,c,[],true))
verifyError(testCase,@()fit_recording_drift(single,c,{},"continuous"), ...
    'fit_physiology_alignment:UnstableTiming')
verifyError(testCase,@()fit_recording_drift(single,c,{},"leading"), ...
    'fit_physiology_alignment:UnstableTiming')
end

function testRescanIssueRetainsDiagnostic(testCase)
[w,c] = fixture([120 162 7]);
[fit,probes,issue] = fit_recording_drift(w,c,{},"continuous",[],[],@unresolved);
verifyEmpty(testCase,fit)
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:UnresolvedChange')
verifyNumElements(testCase,probes,1)
end

function [probes,terminal,issue] = unresolved(probes,terminal,zones)
assert(size(zones,1)==1)
probes{end+1} = struct('status',"review");
issue = MException('fit_physiology_alignment:UnresolvedChange','Unresolved residual contrast.');
end
