function tests = test_detect_drift_zones
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function w = sample()
t = (30:60:14400)';
w = table(t,0.5+t*9e-6,ones(size(t)),repmat("ECG",size(t)), ...
    repmat("accepted",size(t)),'VariableNames',{'time_sec','delay_sec','segment','pair','status'});
end

function testOppositeChanges(testCase)
w = sample();
t = w.time_sec;
w.delay_sec = w.delay_sec + .048*min(1,max(0,(t-3000)/320)) - .010*min(1,max(0,(t-8100)/54));
w.status(137:138) = "bad signal";
c = detect_drift_zones(w);
verifyEqual(testCase,height(c),2)
verifyEqual(testCase,c.center_sec,[3160;8127],'AbsTol',180)
verifyEqual(testCase,c.contrast_sec,[.048;-.010],'AbsTol',.003)
end

function testNoMixingOrFalseAlarms(testCase)
w = sample();
w.delay_sec(101:end) = w.delay_sec(101:end)+.5;
w.segment(101:end) = 2;
w.delay_sec(30) = 1.1;
w.status(70:80) = "weak";
w.delay_sec(70:80) = -.3;
b = w;
b.pair(:) = "EOG_M2";
b.delay_sec = b.delay_sec-.01;
verifyEmpty(testCase,detect_drift_zones([w;b]))
end
