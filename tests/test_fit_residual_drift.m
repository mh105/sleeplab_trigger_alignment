function tests = test_fit_residual_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testBoundedChangeWithWitnessBias(testCase)
t = (10:20:1790)';
for sign = [1 -1]
    % The residual clock already has its ordinary and first drift removed.
    truth = sign*.020*min(1,max(0,(t-600)/600));
    y = truth + .0003*sin(t);
    primary = fit_residual_drift(t,y,20,[0 1800],false);
    witness = fit_residual_drift(t,y+.008,20,[0 1800],true);
    verifyEqual(testCase,primary.bias_sec,0)
    verifyEqual(testCase,witness.bias_sec,.008,'AbsTol',.0002)
    for fit = [primary witness]
        verifyEqual(testCase,fit.status,"accepted",fit.reason)
        verifyFalse(testCase,fit.terminal)
        verifyEqual(testCase,fit.zone(1:2),[600 1200],'AbsTol',5)
        verifyEqual(testCase,fit.zone(3),sign*.020,'AbsTol',.0002)
        verifyEqual(testCase,fit.n_blocks,12)
        verifyLessThan(testCase,fit.cv_mae_sec(1),min(fit.cv_mae_sec(2:3)))
        verifyLessThan(testCase,fit.spread_sec,.010)
        verifyLessThan(testCase,fit.slope_deviation,.5)
        verifyLessThan(testCase,fit.p95_sec,.015)
    end
end
end

function testSecondaryChangeThroughEnd(testCase)
t = (10:20:1790)';
origin = 12000;
y = -.033*max(t-610,0)/1190+.0003*sin(t);
fit = fit_residual_drift(t+origin,y,20,origin+[0 1800]);
verifyEqual(testCase,fit.status,"accepted",fit.reason)
verifyTrue(testCase,fit.terminal)
verifyEqual(testCase,fit.zone(1),origin+610,'AbsTol',5)
verifyEqual(testCase,fit.zone(2),origin+1800)
verifyEqual(testCase,fit.zone(3),-.033,'AbsTol',.0002)
end

function testSecondaryStabilityLimits(testCase)
% Smooth perturbations change the fitted knots differently under deletion.
% Exercise the 10 ms absolute spread and 50% relative slope independently.
t = (10:20:1790)';
truth = min(1,max(0,(t-600)/600));
fit = fit_residual_drift(t,.040*truth+.004*sin(t/350*pi),20,[0 1800]);
verifyEqual(testCase,fit.status,"accepted",fit.reason)
verifyGreaterThan(testCase,fit.spread_sec,.005)
verifyLessThan(testCase,fit.spread_sec,.010)
fit = fit_residual_drift(t,.040*truth+.004*sin(t/250*pi),20,[0 1800]);
verifyEqual(testCase,fit.status,"review")
verifyGreaterThan(testCase,fit.spread_sec,.010)
verifyLessThan(testCase,fit.slope_deviation,.5)
fit = fit_residual_drift(t,.018*truth+.0045*sin(t/275*pi),20,[0 1800]);
verifyEqual(testCase,fit.status,"review")
verifyLessThan(testCase,fit.spread_sec,.010)
verifyGreaterThan(testCase,fit.slope_deviation,.5)
end

function testNoStepsOrIsolatedPeaks(testCase)
t = (10:20:1790)';
for y = [.035*(t>=900) .04*min(1,max(0,(t-895)/20+.5)) .1*(t==970) zeros(size(t))]
    fit = fit_residual_drift(t,y,20,[0 1800]);
    verifyEqual(testCase,fit.status,"review")
end
end

function testMissingInteriorOrTail(testCase)
t = (10:20:1790)';
y = .03*min(1,max(0,(t-640)/560));
keep = t<790 | t>1070;
fit = fit_residual_drift(t(keep),y(keep),20,[0 1800]);
verifyEqual(testCase,fit.status,"review")
y = .035*max(t-610,0)/1190;
keep = t<1400;
fit = fit_residual_drift(t(keep),y(keep),20,[0 1800]);
verifyEqual(testCase,fit.status,"review")
end
