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

function testMastoidCanProposeIndependentlyOfEcgPolarity(testCase)
w = sample();
w.peak_r = -ones(height(w),1);
w.delay_sec = w.delay_sec + .048*min(1,max(0,(w.time_sec-3000)/320));
eye = w;
eye.pair(:) = "EOG_M2";
mastoid = w;
mastoid.pair(:) = "Mastoid";
% An undecided ECG vote must not suppress the mastoid comparison, even
% though both use Lm-Rm. Retain all corroborating proposals at this center.
c = detect_drift_zones([w;eye;mastoid],0);
verifyEqual(testCase,c.pair,["Mastoid";"EOG_M2"])
verifyEqual(testCase,c.contrast_sec,[.048;.048],'AbsTol',.003)
end

function testUndecidedPolarityCannotProposeChanges(testCase)
% A 41:13 split between opposite peaks can mimic two changes in delay.
w = sample();
w = w(1:54,:);
w.segment(:) = 5;
w.peak_r = -ones(height(w),1);
w.peak_r(21:33) = 1;
w.delay_sec(21:33) = w.delay_sec(21:33)-.033;
[w,vote] = filter_ecg_polarity(w);
verifyEqual(testCase,vote,0)
verifyEqual(testCase,height(detect_drift_zones(removevars(w,'peak_r'))),2)
verifyEmpty(testCase,detect_drift_zones(w))
eye = w;
eye.pair(:) = "EOG_M2";
eye.peak_r(:) = 1;
other = eye;
other.segment(:) = 1;
other.pair(:) = "ECG";
other.peak_r(:) = -1;
other.time_sec = other.time_sec-3600;
pooled = [other;w;eye];
c = detect_drift_zones(pooled,[-1;0;0;0;vote]);
verifyEqual(testCase,c.segment,[1;1;5;5])
verifyEqual(testCase,c.pair,["ECG";"ECG";"EOG_M2";"EOG_M2"])
verifyEqual(testCase,detect_drift_zones(pooled),c)
end

function testDecisiveVoteSurvivesFiltering(testCase)
% 16 of 20 is decisive even though fewer than 20 remain after filtering.
w = sample();
w = w(1:20,:);
w.peak_r = ones(20,1);
w.peak_r([1 2 19 20]) = -1;
w.delay_sec(11:end) = w.delay_sec(11:end)+.03;
[filtered,vote] = filter_ecg_polarity(w);
verifyEqual(testCase,vote,1)
c = detect_drift_zones(filtered,vote);
verifyEqual(testCase,height(c),1)
verifyEqual(testCase,detect_drift_zones(filtered),c)
verifyEqual(testCase,detect_drift_zones(w,vote),c)
verifyEmpty(testCase,detect_drift_zones(filtered,0))
end
