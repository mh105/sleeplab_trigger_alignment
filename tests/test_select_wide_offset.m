function tests = test_select_wide_offset
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testDiscoveryMedianFrozenAndPreferredMethods(testCase)
w = (1:20)';
lag = 121.425 + .001*w + .060*(mod(w,2)==0);
peaks = [observations("ECG",w,lag+.018,.4); ...
    observations("EOG_M2",w,lag+.004,-.21);observations("Mastoid",w,lag,-.19)];
[c,report] = select_wide_offset(flipud(peaks));
verifyEqual(testCase,c.pairs,["Mastoid","EOG_M2"])
verifyEqual(testCase,c.delay_sec,121.437,'AbsTol',1e-10)
verifyEqual(testCase,[c.discovery_count c.validation_count],[10 10])
verifyEqual(testCase,nnz(report.status=="confirmed"),3)
end

function testFourPerHalfWithGapsAndNegativeDelay(testCase)
p = example([1;4;5;6;9;14;15;20],-12.345);
c = select_wide_offset(p);
verifyEqual(testCase,c.delay_sec,-12.345,'AbsTol',1e-10)
verifyEqual(testCase,[c.discovery_count c.validation_count],[4 4])
% Missing windows retain their original IDs. A missing member in either
% half leaves just three agreements for that half.
verifyEmpty(testCase,select_wide_offset(p(2:end,:)))
p.peak_r(2) = NaN;
verifyEmpty(testCase,select_wide_offset(p))
verifyEmpty(testCase,select_wide_offset(p([],:)))
end

function testSameMethodsAndSignsMustRepeat(testCase)
p = example((1:20)',-20);
verifyEmpty(testCase,select_wide_offset(p(p.pair=="Mastoid",:)))
change = p.pair=="Mastoid" & mod(p.window,2)==0;
q = p;
q.pair(change) = "EOG_M2";
verifyEmpty(testCase,select_wide_offset(q))
q = p;
q.peak_r(change) = -q.peak_r(change);
verifyEmpty(testCase,select_wide_offset(q))
q = p;
q.delay_sec(mod(p.window,2)==0) = -19.89;
verifyEmpty(testCase,select_wide_offset(q))
end

function testPeakStrengthAndSearchBounds(testCase)
for x = [0 2.5 -2.5 179.96 -180 250]
    verifyEmpty(testCase,select_wide_offset(example((1:20)',x)))
end
p = example((1:20)',3);
p.peak_r(:) = -.10;
p.delay_sec(p.pair=="Mastoid") = 3.03;
verifyNotEmpty(testCase,select_wide_offset(p))
q = p;
q.peak_r(q.pair=="ECG") = .099;
verifyEmpty(testCase,select_wide_offset(q))
p.delay_sec(p.pair=="Mastoid") = 3.031;
verifyEmpty(testCase,select_wide_offset(p))
end

function testChanceMatchesAndContradictoryClusters(testCase)
p = example((1:20)',12);
p.delay_sec = p.delay_sec+p.window;
verifyEmpty(testCase,select_wide_offset(p))
p = example((1:20)',12);
p.delay_sec(p.window>10) = 13;
[c,report] = select_wide_offset(p);
verifyEmpty(testCase,c)
verifyTrue(testCase,any(report.status=="conflict"))
% A second recurring explanation confined to validation also vetoes.
p = example((1:20)',12);
p.delay_sec(ismember(p.window,[2 4 6 8])) = 13;
verifyEmpty(testCase,select_wide_offset(p))
end

function testCompetingPairCannotBeOverruledByRanking(testCase)
w = (1:20)';
p = [example(w,15); observations("EOG_M2",w,-8,.28); ...
    observations("EOG_bipolar",w,-8,-.42)];
verifyEmpty(testCase,select_wide_offset(p))
% Four validation windows with reversed polarity veto the six matching
% windows, even if the measured lag stays exactly the same.
p = example(w,15);
change = p.pair=="ECG" & ismember(p.window,[2 4 6 8]);
p.peak_r(change) = -p.peak_r(change);
verifyEmpty(testCase,select_wide_offset(p))
end

function testMedianBetweenPeaksAndFrozenRadius(testCase)
p = example((1:8)',9);
p.delay_sec(ismember(p.window,[1 3])) = 8.90;
p.delay_sec(ismember(p.window,[5 7])) = 9.10;
p.delay_sec(mod(p.window,2)==0) = 9.10;
c = select_wide_offset(p);
verifyEqual(testCase,c.delay_sec,9,'AbsTol',1e-10)
p.delay_sec(p.window==8) = 9.101;
verifyEmpty(testCase,select_wide_offset(p))
end

function testInvalidPeaks(testCase)
p = example((1:10)',10);
id = 'select_wide_offset:InvalidPeaks';
verifyError(testCase,@()select_wide_offset([p;p(1,:)]),id)
verifyError(testCase,@()select_wide_offset(removevars(p,'peak_r')),id)
q = p; q.pair(1) = "unknown";
verifyError(testCase,@()select_wide_offset(q),id)
for x = [0 1.5 21 NaN]
    q = p; q.window(1) = x;
    verifyError(testCase,@()select_wide_offset(q),id)
end
end

function testDiagnosticForConfirmedAndUnconfirmedCenters(testCase)
visibility = get(groot,'defaultFigureVisible');
testCase.addTeardown(@set,groot,'defaultFigureVisible',visibility)
set(groot,'defaultFigureVisible','off')
for n = [3 20]
    peaks = example((1:n)',121.4);
    [candidate,checks] = select_wide_offset(peaks);
    h = plot_wide_search(peaks,checks,candidate);
    testCase.addTeardown(@delete,h)
    verifyNotEmpty(testCase,findall(h,'Tag','wide_delays'))
    verifyNotEmpty(testCase,findall(h,'Tag','wide_pairs'))
    verifyEqual(testCase,~isempty(findall(h,'Tag','wide_consensus')),n==20)
end
end

function p = example(w,t)
p = [observations("Mastoid",w,t,-.25);observations("ECG",w,t,.28)];
end

function p = observations(name,w,t,r)
p = table(w,repmat(name,size(w)),t+zeros(size(w)),r+zeros(size(w)), ...
    'VariableNames',{'window','pair','delay_sec','peak_r'});
end
