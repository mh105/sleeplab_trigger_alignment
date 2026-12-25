function tests = test_fit_terminal_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testSignedChangesThroughKnownEnd(testCase)
interval = [12000 14400];
t = (12010:20:14390)';
for rate = [-160 160]*1e-6
    y = 0.42 + 8e-6*t + rate*max(0,t-12900) + .0004*sin(t);
    fit = fit_terminal_drift(t,y,20,interval);
    verifyEqual(testCase,fit.status,"accepted",fit.reason)
    verifyEqual(testCase,fit.zone(1),12900,'AbsTol',5)
    verifyEqual(testCase,fit.zone(2),interval(2))
    verifyEqual(testCase,fit.zone(3),rate*1500,'AbsTol',.001)
    verifyEqual(testCase,fit.baseline(2),8e-6,'AbsTol',1e-6)
    verifyEqual(testCase,fit.rates.status,"consistent")
    verifyLessThan(testCase,fit.spread_sec,.005)
    verifyLessThan(testCase,fit.p95_sec,.015)
end
end

function testRetryRequiresRevalidation(testCase)
t = (10:20:4790)';
y = .2 + 8e-6*t + 170e-6*max(0,t-1200);
extra = .037*min(1,max(0,(t-3800)/650));
first = fit_terminal_drift(t,y+extra,20,[0 4800]);
verifyEqual(testCase,first.status,"retry",first.reason)
verifyTrue(testCase,first.p95_sec>.015 || first.spread_sec>.005)
verifyEqual(testCase,first.rates.status,"consistent")
final = fit_terminal_drift(t,y,20,[0 4800]);
verifyEqual(testCase,final.status,"accepted",final.reason)
end

function testNoRetryOnMissingEvidence(testCase)
t = (10:20:2390)';
y = 0.25+6e-6*t+120e-6*max(0,t-900);
for keep = {abs(t-900)>140, t<2100, t<1150 | t>2100, t<200}
    fit = fit_terminal_drift(t(keep{1}),y(keep{1}),20,[0 2400]);
    verifyEqual(testCase,fit.status,"review",fit.reason)
end
end

function testStraightLineAndBlurredJump(testCase)
t = (5:10:1795)';
y = 0.25-4e-6*t;
ordinary = fit_terminal_drift(t,y,10,[0 1800]);
verifyEqual(testCase,ordinary.status,"linear")
for delta = [-.08 .08]
    observed = y + delta*min(1,max(0,(t-753)/10+.5));
    fit = fit_terminal_drift(t,observed,10,[0 1800]);
    verifyEqual(testCase,fit.status,"review",fit.reason)
end
end
