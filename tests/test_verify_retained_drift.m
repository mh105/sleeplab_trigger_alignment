function tests = test_verify_retained_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testContinuousOnlyAndNoConflictWaiver(testCase)
[p,w,clock] = fixture();
stop = 'fit_physiology_alignment:UnresolvedChange';
verifyError(testCase,@()fit_recording_drift(w,clock,p,"leading"),stop)
verifyError(testCase,@()fit_recording_drift(w,clock,p),stop)
[fit,out] = fit_recording_drift(w,clock,p,"continuous");
verifyEqual(testCase,out{1}.status,"retained")
verifyEmpty(testCase,fit.zones)
p{1}.allow_retention = false;
verifyError(testCase,@()fit_recording_drift(w,clock,p,"continuous"),stop)
end

function testMatchedLocalWindowsAndDelivery(testCase)
[p,w,~,fit,a] = fixture();
[p,issue] = verify_retained_drift(p,w,fit);
verifyEmpty(testCase,issue)
verifyEqual(testCase,p{1}.retention.count,[5 6 5])
verifyEqual(testCase,p{1}.retention.max_abs_sec,.006,'AbsTol',1e-10)
[out,issue] = verify_retained_drift(p,w,fit,a);
verifyEmpty(testCase,issue)
verifyEqual(testCase,out{1}.retention_delivery.flank_sec,[.012 .012],'AbsTol',1e-10)
% Flank contrast alone can fail, even with all peaks under 15 ms.
a.delay_sec = .009*sign(a.delay_sec);
[~,issue] = verify_retained_drift(p,w,fit,a);
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:UnresolvedChange')
end

function testFailedPrecheckReturnsDiagnosticsButNoTiming(testCase)
[p,w,clock] = fixture();
w.status(ismember(w.time_sec,[8850 8910 8970])) = "weak";
verifyError(testCase,@()fit_recording_drift(w,clock,p,"continuous"), ...
    'fit_physiology_alignment:UnresolvedChange')
[fit,p,issue] = fit_recording_drift(w,clock,p,"continuous");
verifyEmpty(testCase,fit)
verifyEqual(testCase,p{1}.status,"review")
verifyEqual(testCase,p{1}.retention.max_gap_sec,240)
verifySubstring(testCase,issue.message,'240')
end

function testGapAndPolarity(testCase)
[p,w,~,fit,a] = fixture();
[p,issue] = verify_retained_drift(p,w,fit);
verifyEmpty(testCase,issue)
t = a.local_sec-p{1}.candidate.center_sec;
a.peak_r(t>=-150 & t<=-90) = -1;
[out,issue] = verify_retained_drift(p,w,fit,a);
verifyEmpty(testCase,issue)
verifyEqual(testCase,out{1}.retention_delivery.max_gap_sec,180)
a.status(t==-30) = "unconfirmed";
[out,issue] = verify_retained_drift(p,w,fit,a);
verifyEqual(testCase,out{1}.retention_delivery.max_gap_sec,240)
verifySubstring(testCase,issue.message,'240')
end

function testInsufficientConfirmationAndMissingFlank(testCase)
[p,w,~,fit,a] = fixture();
[out,~] = verify_retained_drift(p,w,fit);
t = a.local_sec-p{1}.candidate.center_sec;
a.status(ismember(t,[-390 -90 90 390])) = "weak";
[result,issue] = verify_retained_drift(out,w,fit,a);
verifyEqual(testCase,result{1}.retention_delivery.count,[4 4 4])
verifyNotEmpty(testCase,issue)
w.status(t>200) = "bad signal";
[~,issue] = verify_retained_drift(p,w,fit);
verifyNotEmpty(testCase,issue)
end

function testAnyProposingSignalAndBothResidualLimits(testCase)
[p,w,~,fit,a] = fixture();
z = p{1}.candidate;
p{1}.contrasts = [z;z];
p{1}.contrasts.pair(2) = "ECG";
[~,issue] = verify_retained_drift(p,w,fit);
verifyNotEmpty(testCase,issue)
p{1} = rmfield(p{1},'contrasts');
p{1}.candidate.contrast_sec = -.0151;
[~,issue] = verify_retained_drift(p,w,fit);
verifyNotEmpty(testCase,issue)
p{1}.candidate.contrast_sec = -.015;
[out,issue] = verify_retained_drift(p,w,fit);
verifyEmpty(testCase,issue)
idx = w.local_sec==3030;
a.delay_sec(idx) = .0151;
[~,issue] = verify_retained_drift(out,w,fit,a);
verifyNotEmpty(testCase,issue)
w.delay_sec(idx) = w.delay_sec(idx)-.03;
[~,issue] = verify_retained_drift(p,w,fit);
verifyNotEmpty(testCase,issue)
end

function [probes,w,clock,fit,a] = fixture()
c = table(2,"EOG_M2",3000,.012,'VariableNames', ...
    {'segment','pair','center_sec','contrast_sec'});
probes = {struct('candidate',c,'status',"review",'reason',"Unstable local fit", ...
    'allow_retention',true)};
fit = struct('offset_sec',.35,'drift_sec_per_sec',1e-5);
clock = struct('start_sec',[0;6000],'duration_sec',12000,'usable_sec',[0 12000]);
time_sec = (30:60:11970)';
segment = 1+(time_sec>=6000);
local_sec = time_sec-clock.start_sec(segment);
delay_sec = physiology_delay(fit,time_sec);
pair = repmat("EOG_M2",size(time_sec));
peak_r = ones(size(time_sec));
status = repmat("accepted",size(time_sec));
w = table(segment,time_sec,local_sec,pair,peak_r,delay_sec,status);
a = w;
a.delay_sec = .006*sign(local_sec-3000).*(abs(local_sec-3000)<480 & segment==2);
w.delay_sec = w.delay_sec+a.delay_sec;
end
