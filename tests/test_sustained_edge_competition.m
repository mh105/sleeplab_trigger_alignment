function tests = test_sustained_edge_competition
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testSingleBendAtEachMatchedEdge(testCase)
% Two three-hour segments. A +7 ms rise in the first hour previously
% became an apparent -9.5 ms interior change at 4380 to 9780 s.
for width = [3600 1200]
    expected = [0 width .007;21600-width 21600 -.007];
    [w,c] = fixture(expected);
    [z,r] = detect_sustained_drift(w,c);
    assertSize(testCase,z,[2 3])
    verifyEqual(testCase,z,expected,'AbsTol',1e-8)
    verifyEqual(testCase,r.segment,[1;2])
    verifyEqual(testCase,r.witness,["ECG";"ECG"])
    verifyEmpty(testCase,detect_sustained_drift(w(w.pair=="Mastoid",:),c))
end
end

function testInteriorWithBothFlanksKeepsPriority(testCase)
% The scan includes a true recording edge but both knots are observed.
expected = [1800 5400 .007;16200 19800 -.007];
[w,c] = fixture(expected);
z = detect_sustained_drift(w,c);
verifyEqual(testCase,z,expected,'AbsTol',1e-8)
end

function [w,c] = fixture(zones)
t = (30:60:21570)';
c = struct('start_sec',[0;10800],'duration_sec',21600,'usable_sec',[0 21600], ...
    'ecg_polarity',[1;-1]);
model = struct('offset_sec',.28,'drift_sec_per_sec',2e-6,'zones',zones);
a = table(t,physiology_delay(model,t),1+(t>=10800),repmat("Mastoid",size(t)), ...
    repmat("accepted",size(t)),ones(size(t)), ...
    'VariableNames',{'time_sec','delay_sec','segment','pair','status','peak_r'});
b = a;
b.pair(:) = "ECG";
b.peak_r = c.ecg_polarity(b.segment);
b.delay_sec = b.delay_sec+.006;
w = sortrows([a;b],'time_sec');
end
