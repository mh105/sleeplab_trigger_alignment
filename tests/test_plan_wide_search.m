function tests = test_plan_wide_search
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testClusterRequiresClinicalLossAndEmptyTail(testCase)
[flat,w,c,s,u] = fixture();
plan = plan_wide_search(flat,w,c,s,u);
verifyEqual(testCase,plan.restart{:,:},[1 2 9600 10900 10000 10600])
verifyEqual(testCase,numel(plan.centers),20)
verifyGreaterThanOrEqual(testCase,min(diff(plan.centers)),426)
verifyGreaterThanOrEqual(testCase,plan.centers(1),515)
verifyLessThanOrEqual(testCase,plan.centers(end),11785)
verifyEmpty(testCase,plan_wide_search([],w,c,s,u))
% Duration relative to the gap does not govern the retry. The empty
% ordinary tail and the independent post-gap measurements still do.
brief = plan_wide_search([10001 10001.25],w,c,s,u);
verifyEqual(testCase,brief.restart{:,:},[1 2 10001 10001.25 10000 10600])
verifyNotEmpty(testCase,plan_wide_search(flat(1,:),w,c,s,u))
verifyEmpty(testCase,plan_wide_search([flat;12000 12500],w,c,s,u))
verifyEmpty(testCase,plan_wide_search(flat,w,c,s,[0 10000;0 6000]))
short = s;
short.auto_shortened = [false;true];
verifyEmpty(testCase,plan_wide_search(flat,w,c,short,u))
few = w;
few.status(20:end) = "polarity mismatch";
few.status(few.segment==2) = "weak";
verifyEmpty(testCase,plan_wide_search(flat,few,c,s,u))
for status = ["accepted","polarity mismatch"]
    w.status(end) = status;
    verifyEmpty(testCase,plan_wide_search(flat,w,c,s,u))
end
w.status(:) = "unavailable";
verifyEmpty(testCase,plan_wide_search(flat,w,c,s,u))
end

function testSupportedInsideContinuousTriggerSegment(testCase)
[flat,w,c,s,~] = fixture();
c.start_sec = 0;
w.segment(:) = 1;
w.local_sec = w.time_sec;
s = s(1,:);
s.edf_duration_sec = c.usable_sec(2);
plan = plan_wide_search(flat,w,c,s,c.usable_sec);
verifyEqual(testCase,plan.restart{:,:},[1 1 9600 10900 9600 10900])
end

function testRequireNewEvidenceBeforeAndAfterResampling(testCase)
[flat,w,c,s,u] = fixture();
plan = plan_wide_search(flat,w,c,s,u);
fit = struct('offset_sec',.45,'drift_sec_per_sec',0,'restarts',plan.restart, ...
    'support',["Mastoid","EOG_M2"]);
fit.restarts.coarse_sec = 121;
fit.restarts.shift_sec = -.04;
candidate = struct('delay_sec',121.41,'centers',plan.centers);
w.status(:) = "accepted";
w.delay_sec = physiology_delay(fit,w.time_sec);
eog = w;
eog.pair(:) = "EOG_M2";
w = [w;eog];
verifyEmpty(testCase,verify_wide_search(w,fit,candidate))
after = w;
after.delay_sec(:) = 0;
verifyEmpty(testCase,verify_wide_search(w,fit,candidate,after))
other = after.pair=="EOG_M2" & after.segment==2 & ~ismember(after.local_sec,plan.centers);
after.delay_sec(other) = .021;
verifyNotEmpty(testCase,verify_wide_search(w,fit,candidate,after))
% A third fit that failed the original local accuracy test cannot count
% in place of a method that was lost in delivery.
extra = eog;
extra.pair(:) = "ECG";
extra.delay_sec = extra.delay_sec+.02;
delivered = extra;
delivered.delay_sec(:) = 0;
fit.support(end+1) = "ECG";
verifyNotEmpty(testCase,verify_wide_search([w;extra],fit,candidate,[after;delivered]))
w.status(other) = "unavailable";
verifyNotEmpty(testCase,verify_wide_search(w,fit,candidate))
end

function [flat,w,c,s,u] = fixture()
flat = [9600 10450;10620 10795;10815 10900];
c = struct('start_sec',[0;10600],'usable_sec',[0 22600]);
s = table([10000;12000],'VariableNames',{'edf_duration_sec'});
u = [0 10000;0 12000];
t = [(60:60:9540)';10600+(360:60:11940)'];
j = 1+(t>10000);
w = table(t,j,t-c.start_sec(j),repmat("Mastoid",size(t)),repmat("accepted",size(t)), ...
    'VariableNames',{'time_sec','segment','local_sec','pair','status'});
w.status(j==2) = "weak";
end
