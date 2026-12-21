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
after.delay_sec(20:22) = 0.03;
verifyError(testCase,@() verify_physiology_alignment(before,after,fit,6000,1), ...
    'verify_physiology_alignment:ResidualDelay')
end

function testMismatchedWindows(testCase)
[before,after,fit] = measurements();
verifyError(testCase,@() verify_physiology_alignment(before,after(2:end,:),fit,6000,1), ...
    'verify_physiology_alignment:WindowMismatch')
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
