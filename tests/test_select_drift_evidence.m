function tests = test_select_drift_evidence
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testEyeWindowsCanSupportDeceleration(testCase)
p = example();
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"accepted",p.reason)
verifyEqual(testCase,p.width_sec,10)
verifyEqual(testCase,p.pair,"EOG_M2")
verifyEqual(testCase,p.fit.zone(1:2),[330 630],'AbsTol',.5)
verifyEqual(testCase,p.fit.zone(3),-.040,'AbsTol',.0002)
end

function testDisagreeingEyesAndBeats(testCase)
p = example();
p.beats = p.windows10;
p.beats.delay_sec = .7-p.beats.delay_sec;
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"review")
end

function testNeverRecoverUnobservedChange(testCase)
p = example();
p.windows10.status(:) = "bad signal";
p.windows20.status(:) = "weak";
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"review")
end

function p = example()
p.candidate = struct('pair',"EOG_M2",'contrast_sec',-.040,'center_sec',480);
for width = [10 20]
    t = (10:width:950)';
    y = .32+1e-5*t-.04*max(0,min(1,(t-330)/300));
    p.("windows"+width) = table(t,y,repmat("accepted",size(t)),repmat("EOG_M2",size(t)), ...
        'VariableNames',{'time_sec','delay_sec','status','pair'});
end
p.beats = p.windows10([],:);
end
