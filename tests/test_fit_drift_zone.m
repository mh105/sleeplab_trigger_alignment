function tests = test_fit_drift_zone
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testSignedRampsWithOrdinaryDrift(testCase)
% A short change observed at individual beats and a longer deceleration
% observed through a set of disjoint 10 s correlations.
for trial = [1 60 .010 .25; 10 300 -.050 10]'
    t = (12000:trial(1):12960)';
    u = 12420;
    v = u + trial(2);
    y = 0.42 + t*8e-6 + trial(3)*min(1,max(0,(t-u)/(v-u)));
    y = y + 0.0005*sin(t);
    fit = fit_drift_zone(t,y,trial(4));
    verifyEqual(testCase,fit.status,"accepted",fit.reason)
    verifyEqual(testCase,fit.zone(1:2),[u v],'AbsTol',6)
    verifyEqual(testCase,fit.zone(3),trial(3),'AbsTol',.001)
    verifyEqual(testCase,fit.baseline*[1;t(1)],0.42+t(1)*8e-6,'AbsTol',.001)
    verifyLessThan(testCase,fit.cv_mae_sec(1),min(fit.cv_mae_sec(2:3)))
    verifyLessThan(testCase,fit.spread_sec,.005)
end
end

function testStraightLineWithIsolatedOutlier(testCase)
t = (0:10:900)';
y = 0.31 - 4e-6*t;
y(23) = y(23)+0.25;
fit = fit_drift_zone(t,y,10);
verifyEqual(testCase,fit.status,"linear")
end

function testStepAndWindowBlurredStepAreNotRamps(testCase)
t = (0:2:900)';
for width = [.25 20]
    y = .45 + 9e-6*t - .1*min(1,max(0,(t-452)/width+.5));
    fit = fit_drift_zone(t,y,width);
    verifyEqual(testCase,fit.status,"review")
end
end

function testCannotBridgeMissingEvidence(testCase)
t = (0:10:960)';
y = .6 + .045*min(1,max(0,(t-300)/300));
for keep = {t<290 | t>610, t<360 | t>540, t<120}
    fit = fit_drift_zone(t(keep{1}),y(keep{1}),10);
    verifyEqual(testCase,fit.status,"review")
end
end
