function tests = test_filter_eog_polarity
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testIndependentVotesAfterQualityChecks(testCase)
a = sample("EOG_M2",40);
a.peak_r(17:end) = .7;
a.status(21:40) = "weak";
b = sample("EOG_bipolar",40);
b.peak_r(1:32) = .7;
raw = [a;b;sample("ECG",40);sample("Mastoid",40)];
[filtered,signs] = filter_eog_polarity(raw);
verifyEqual(testCase,signs,[-1 1])
expected = raw;
expected.status([17:20 73:80]) = "polarity mismatch";
verifyEqual(testCase,filtered,expected)
% The 16 retained M2 windows do not meet full-fit coverage.
verifyError(testCase,@()fit_physiology_alignment(filtered(1:40,:),2400,1), ...
    'fit_physiology_alignment:InsufficientCoverage')
end

function testInconclusiveVoteNeverSuppressesEvidence(testCase)
a = sample("EOG_M2",19);
a.peak_r(1) = .7;
b = sample("EOG_bipolar",100);
b.peak_r(1:21) = .7;
[filtered,signs] = filter_eog_polarity([a;b]);
verifyEqual(testCase,signs,[0 0])
verifyEqual(testCase,filtered,[a;b])
verifyError(testCase,@()fit_physiology_alignment(b,6000,1), ...
    'fit_physiology_alignment:UnstablePolarity')
end

function testEarlyMaskedPolarityChangesAndRealDrift(testCase)
% Like the early bipolar EOG in sas_042, some recovered windows select
% an opposite-signed peak while the true delay continues smoothly.
for pair = ["EOG_M2" "EOG_bipolar"]
    w = sample(pair,200);
    w.masked(1:25) = true;
    w.peak_r(1:15) = .4;
    w.delay_sec(1:15) = w.delay_sec(1:15)+.026;
    verifyNotEmpty(testCase,detect_drift_zones(w))
    filtered = filter_eog_polarity(w);
    verifyEqual(testCase,nnz(filtered.status=="polarity mismatch"),15)
    verifyEqual(testCase,filtered(16:end,:),w(16:end,:))
    verifyEmpty(testCase,detect_drift_zones(filtered))
    filtered.delay_sec(100:end) = filtered.delay_sec(100:end)+.035;
    c = detect_drift_zones(filtered);
    verifyEqual(testCase,c.pair,pair)
    verifyEqual(testCase,c.contrast_sec,.035,'AbsTol',1e-10)
end
end

function testFineGridsAndDeliveryReuseOriginalSigns(testCase)
raw = sample("EOG_M2",100);
[before,signs] = filter_eog_polarity(raw);
verifyEqual(testCase,signs,[-1 0])
fine = [raw;sample("EOG_bipolar",100)];
fine.peak_r(1:90) = .7;
fine.peak_r(101:110) = .7;
locked = filter_eog_polarity(fine,signs);
verifyEqual(testCase,nnz(locked.status=="polarity mismatch"),90)
verifyEqual(testCase,locked(91:end,:),fine(91:end,:))
fit = fit_physiology_alignment(before,6000,1);
after = locked(1:100,:);
after.delay_sec(:) = 0;
verifyError(testCase,@()verify_physiology_alignment(before,after,fit,6000,1), ...
    'verify_physiology_alignment:InsufficientEvidence')
end

function w = sample(name,n)
time_sec = (30:60:n*60)';
pair = repmat(name,n,1);
peak_r = -.6*ones(n,1);
delay_sec = -.475+1e-6*time_sec;
status = repmat("accepted",n,1);
segment = ones(n,1);
masked = false(n,1);
w = table(time_sec,pair,delay_sec,peak_r,status,segment,masked);
end
