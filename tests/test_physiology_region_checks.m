function tests = test_physiology_region_checks
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testSparseSegmentOffsetAndUnobservedSegments(testCase)
% A five-window segment can be wrong by a second while every pooled
% percentile looks good. The windows straddle two recording-wide bins.
t = (30:60:29999)';
[w,fit] = measurements([t(t<14520);(14670:150:15270)';t(t>=15480)]);
w.segment(:) = 2;
w.segment(w.time_sec >= 14670) = 4;
w.segment(w.time_sec >= 15480) = 5;
w.delay_sec(w.segment==4) = w.delay_sec(w.segment==4)+1;
% Verify the blind spot in the pooled statistic using the actual fitter.
w.peak_r = -0.6*ones(height(w),1);
fit = fit_physiology_alignment(w,30000,[],fit.usable_sec);
verifyLessThan(testCase,fit.held_out_p95_sec(3),0.015)
[r,failure] = physiology_region_checks(w,fit,5);
verifyEqual(testCase,failure.identifier,'physiology_region_checks:InconsistentTiming')
verifyEqual(testCase,r.status(1:5),["unobserved";"consistent";"unobserved";"conflict";"consistent"])
verifyEqual(testCase,r.n(4),5)
verifyEqual(testCase,r.median_sec(4),1,'AbsTol',0.001)
verifyEqual(testCase,r.holdout_median_sec(4),1,'AbsTol',1e-10)
verifyTrue(testCase,isnan(r.change_sec(4)))
verifyTrue(testCase,all(isnan(r.median_sec([1 3]))))
verifyEqual(testCase,height(r),15)
end

function testSparseBinDriftAfterNonzeroUsableStart(testCase)
t = (30:60:29999)';
[w,fit] = measurements(7500+t([1:200 203:5:248 251:end]));
fit.usable_sec = [7500 37500];
w.delay_sec(201:210) = w.delay_sec(201:210) + linspace(-.05,.05,10)';
w.peak_r = -0.6*ones(height(w),1);
fit = fit_physiology_alignment(w,37500,[],fit.usable_sec);
verifyLessThan(testCase,fit.held_out_p95_sec(3),0.015)
[r,failure] = physiology_region_checks(w,fit,1);
verifyNotEmpty(testCase,failure)
bin = r(r.kind == "bin" & r.index == 5,:);
verifyTrue(testCase,bin.is_failure)
verifyEqual(testCase,bin.n,10)
verifyEqual(testCase,bin.span_sec,2700)
verifyEqual(testCase,bin.median_sec,0,'AbsTol',1e-10)
verifyEqual(testCase,bin.change_sec,0.1,'AbsTol',1e-10)
verifyFalse(testCase,r.is_failure(1))
end

function testSustainedDisagreementCannotCrossBreak(testCase)
[w,fit] = measurements((30:60:29999)');
w.delay_sec(20:22) = w.delay_sec(20:22)-.62;
[r,failure] = physiology_region_checks(w,fit,1);
verifyNotEmpty(testCase,failure)
verifyEqual(testCase,r.median_sec(1),0,'AbsTol',1e-10)
verifyTrue(testCase,r.is_failure(1))
w.segment(22:end) = 2;
[r,failure] = physiology_region_checks(w,fit,2);
verifyEmpty(testCase,failure)
verifyTrue(testCase,isnan(r.change_sec(3))) % first bin spans two segments
end

function testSmallDeviationAndIsolatedPeaksAreTolerated(testCase)
[w,fit] = measurements((30:60:29999)');
w.delay_sec(30:45) = w.delay_sec(30:45)+.020;
w.delay_sec([20 180]) = -1;
w.delay_sec(105:110) = .001;
w.status(105:110) = "polarity mismatch";
[r,failure] = physiology_region_checks(w,fit,1);
verifyEmpty(testCase,failure)
verifyEqual(testCase,r.n(1),494)
verifyEqual(testCase,r.span_sec(1),29940)
end

function testSecondaryNeedsMatchingLocalReferenceToDiscount(testCase)
[w,fit] = measurements((30:60:29999)');
other = w(8:10,:);
other.pair(:) = "EOG_M2";
other.delay_sec = other.delay_sec+.62;
verifyWarning(testCase,@()physiology_region_checks([w;other],fit,1), ...
    'physiology_region_checks:SecondaryDisagreement')
w.status(8:10) = "weak";
[r,failure] = physiology_region_checks([w;other],fit,1);
verifyNotEmpty(testCase,failure)
verifyTrue(testCase,all(r.pair(r.is_failure) == "EOG_M2"))
end

function testPersistentDisagreementOfSupportedSecondary(testCase)
[w,fit] = measurements((30:60:29999)');
fit.support = ["ECG","EOG_M2"];
other = w;
other.pair(:) = "EOG_M2";
other.delay_sec(8:13) = other.delay_sec(8:13)-.62;
[~,failure] = physiology_region_checks([w;other],fit,1);
verifyNotEmpty(testCase,failure)
end

function testDeliveredUsesZeroAndIgnoresRejectedWindows(testCase)
[w,fit] = measurements((30:60:29999)');
w.delay_sec(:) = .002;
w.delay_sec(1:10) = -.7;
w.status(1:10) = "edge";
[r,failure] = physiology_region_checks(w,fit,1,true);
verifyEmpty(testCase,failure)
verifyEqual(testCase,r.n(1),490)
verifyEqual(testCase,r.p95_abs_sec(1),.002)
w.delay_sec(30:32) = -.7;
[~,failure] = physiology_region_checks(w,fit,1,true);
verifyNotEmpty(testCase,failure)
end

function [w,fit] = measurements(time_sec)
fit = struct('reference',"ECG",'support',"ECG",'offset_sec',.663, ...
    'drift_sec_per_sec',7.697e-6,'usable_sec',[0 30000]);
segment = ones(size(time_sec));
pair = repmat("ECG",size(time_sec));
delay_sec = fit.offset_sec + fit.drift_sec_per_sec*time_sec;
status = repmat("accepted",size(time_sec));
w = table(time_sec,segment,pair,delay_sec,status);
end
