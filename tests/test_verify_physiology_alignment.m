function tests = test_verify_physiology_alignment
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testMissingEdgesAndPolarityChange(testCase)
[before,after,fit] = measurements();
after.status(1:20) = "weak";
verifyError(testCase,@() verify_physiology_alignment(before,after,fit,6000,3), ...
    'verify_physiology_alignment:InsufficientEvidence')
after.status(:) = "accepted";
after.peak_r = -after.peak_r;
verifyError(testCase,@() verify_physiology_alignment(before,after,fit,6000,3), ...
    'verify_physiology_alignment:InsufficientEvidence')
end

function testSustainedErrorBelowGlobalPercentile(testCase)
[before,after,fit] = measurements();
before.segment = ones(height(before),1);
after.segment = before.segment;
fit.usable_sec = [0 6000];
after.delay_sec(20:22) = 0.62;
[delivery,confirmed] = verify_physiology_alignment(before,after,fit,6000,[]);
verifyLessThan(testCase,delivery.p95_abs_sec,0.015)
[~,failure] = physiology_region_checks(confirmed,fit,1,true);
verifyEqual(testCase,failure.identifier,'physiology_region_checks:InconsistentTiming')
end

function testPooledVerificationKeepsMissingSegmentsAndRejectsNewPeaks(testCase)
[before,after,fit] = measurements();
before.segment = repelem([1;2;3],[4 92 4]);
after.segment = before.segment;
before.status(1:4) = "weak";
after.status([5 96]) = "edge";
after.peak_r(100) = -after.peak_r(100);
[delivery,confirmed] = verify_physiology_alignment(before,after,fit,6000,[]);
verifyEqual(testCase,delivery.tested,94)
verifyEqual(testCase,delivery.matched,93)
verifyTrue(testCase,all(confirmed.status([1:4 100])=="unconfirmed"))
after.segment(1) = 2;
verifyError(testCase,@()verify_physiology_alignment(before,after,fit,6000,[]), ...
    'verify_physiology_alignment:WindowMismatch')
end

function testMismatchedWindows(testCase)
[before,after,fit] = measurements();
verifyError(testCase,@() verify_physiology_alignment(before,after(2:end,:),fit,6000,1), ...
    'verify_physiology_alignment:WindowMismatch')
end

function testDeliveryChecksBothEndsOfFittedInterval(testCase)
for start = [0 7500]
    [before,after] = measurements();
    before = before(2:99,:);
    after = after(2:99,:);
    range = start + [0 6000];
    before.time_sec = before.time_sec + start;
    after.time_sec = after.time_sec + start;
    fit = fit_physiology_alignment(before,32400,1,range);
    delivery = verify_physiology_alignment(before,after,fit,32400,1,range);
    verifyEqual(testCase,delivery.matched,98)
    verifyEqual(testCase,delivery.p95_abs_sec,0.002)
    % Losing 19/98 windows still clears 80 percent, but loses one endpoint.
    for lost = {1:19,80:98}
        partial = after;
        partial.status(lost{1}) = "weak";
        verifyError(testCase,@()verify_physiology_alignment(before,partial,fit,32400,1,range), ...
            'verify_physiology_alignment:InsufficientEvidence')
    end
end
end

function testDeliveryCannotChangeRangeOrIncludeExcludedWindows(testCase)
[before,after,fit] = measurements();
fit.usable_sec = [1200 4800];
verifyError(testCase,@()verify_physiology_alignment(before,after,fit,6000,1), ...
    'verify_physiology_alignment:RangeMismatch')
verifyError(testCase,@()verify_physiology_alignment(before,after,fit,6000,1,fit.usable_sec), ...
    'verify_physiology_alignment:WindowOutsideRange')
verifyError(testCase,@()verify_physiology_alignment(before,after,fit,6000,1,[0 9000]), ...
    'verify_physiology_alignment:InvalidRange')
end

function [before,after,fit] = measurements()
time_sec = (30:60:5999)';
pair = repmat("EOG_M2",100,1);
delay_sec = 0.50+0.04*time_sec/6000;
peak_r = -0.9*ones(100,1);
status = repmat("accepted",100,1);
before = table(time_sec,pair,delay_sec,peak_r,status);
after = before;
after.delay_sec(:) = 0.002;
fit.reference = "EOG_M2";
end
