function tests = test_pool_physiology_evidence
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testWeakSharedPeakEmergesOnlyAcrossSegments(testCase)
[s,fit,fs,zero] = fixture();
% A competing lag is almost as strong in every segment. Only signed
% pooling across segments cancels it, leaving the shared r = 0.05 peak.
s.segment = repelem((1:10)',8);
s.sxy(:,zero+fs) = .045*s.n.*(-1).^s.segment;
[result,issue] = pool_physiology_evidence(s,fit,fs);
assertEmpty(testCase,issue)
verifyEqual(testCase,result.support,"Mastoid")
b = result.blocks(result.blocks.selected,:);
verifyEqual(testCase,b.level,"recording")
verifyEqual(testCase,b.peak_r,.05,'AbsTol',1e-10)
% A restart prohibits using the opposite era to cancel the competitor.
edge = s.time_sec(9)-30;
fit.restarts = table(edge-10,edge,edge-10,edge,'VariableNames', ...
    {'gap_start_sec','gap_end_sec','flat_start_sec','flat_end_sec'});
[~,issue] = pool_physiology_evidence(s,fit,fs);
verifyClass(testCase,issue,'MException')
end

function testCoverageNeedsUsableWindowsSpreadAcrossNight(testCase)
[s,fit,fs] = fixture();
for valid = {[],1:9:80,1:50,[1 2 10 18 26 34 42 50 58 66 74 80]}
    w = s;
    w.n(:) = 0;
    w.n(valid{1}) = s.n(valid{1});
    [~,issue] = pool_physiology_evidence(w,fit,fs);
    verifyClass(testCase,issue,'MException')
end
end

function testFlatAndAmbiguousCurvesFail(testCase)
[s,fit,fs,zero] = fixture();
flat = s;
flat.sxy(:) = 0;
close = s;
close.sxy(:,zero+round(.05*fs)) = .047*s.n;
far = s;
far.sxy(:,zero+fs) = -.030*s.n;
for w = {flat,close,far}
    [~,issue] = pool_physiology_evidence(w{1},fit,fs);
    verifyClass(testCase,issue,'MException')
end
end

function testOuterThirdsMustIndependentlyConfirmTimingAndDrift(testCase)
[s,fit,fs,zero] = fixture();
burst = s;
burst.sxy(:) = 0;
burst.sxy(40:41,zero) = .30*s.n(40:41);
drift = s;
% Each local peak is within 15 ms, but their change exceeds 10 ms.
drift.sxy(1:40,:) = circshift(s.sxy(1:40,:),2,2);
drift.sxy(41:end,:) = circshift(s.sxy(41:end,:),-2,2);
[prior,issue] = pool_physiology_evidence(s,fit,fs);
assertEmpty(testCase,issue)
for w = {burst,drift}
    [result,issue] = pool_physiology_evidence(w{1},fit,fs);
    verifyEmpty(testCase,result.support)
    verifyClass(testCase,issue,'MException')
    [~,issue] = pool_physiology_evidence(w{1},fit,fs,prior);
    verifyClass(testCase,issue,'MException')
end
end

function testLocalContradictionsVetoApparentRecordingAgreement(testCase)
[s,fit,fs] = fixture();
shift = circshift(s.sxy,round(.05*fs),2);
for replacement = {shift,-s.sxy}
    w = s;
    % The last tenth contradicts both the full pool and its two halves.
    w.sxy(73:80,:) = replacement{1}(73:80,:);
    [~,issue] = pool_physiology_evidence(w,fit,fs);
    assertClass(testCase,issue,'MException')
    verifyEqual(testCase,issue.identifier,'pool_physiology_evidence:Conflict')
end
end

function testFixedECGPolarityBySegment(testCase)
[s,fit,fs] = fixture("Mastoid");
s.pair(:) = "ECG";
s.segment(41:end) = 2;
s.sxy(41:end,:) = -s.sxy(41:end,:);
[~,issue] = pool_physiology_evidence(s,fit,fs);
verifyClass(testCase,issue,'MException')
s.polarity = [ones(40,1);-ones(40,1)];
[result,issue] = pool_physiology_evidence(s,fit,fs);
verifyEmpty(testCase,issue)
verifyEqual(testCase,result.support,"ECG")
end

function testConflictingSecondarySignalVetoesAnotherSupporter(testCase)
[s,fit,fs] = fixture();
eye = s;
eye.pair(:) = "EOG_bipolar";
eye.sxy(73:end,:) = circshift(eye.sxy(73:end,:),round(.05*fs),2);
[result,issue] = pool_physiology_evidence([s;eye],fit,fs);
verifyEqual(testCase,result.support,"Mastoid")
assertClass(testCase,issue,'MException')
verifyEqual(testCase,issue.identifier,'pool_physiology_evidence:Conflict')
end

function testRejectedModelsAndReferenceCannotSupplySupport(testCase)
[s,fit,fs] = fixture();
other = s;
other.pair(:) = "EOG_M2";
missing = s;
missing.pair(:) = "EOG_bipolar";
missing.n(:) = 0;
fit.pair_status(fit.pair_names=="EOG_M2") = "held-out error";
primary = s;
primary.pair(:) = "ECG";
primary.polarity(:) = 1;
[result,issue] = pool_physiology_evidence([primary;other;missing;s],fit,fs);
verifyEmpty(testCase,issue)
verifyEqual(testCase,result.support,"Mastoid")
[~,issue] = pool_physiology_evidence([primary;other],fit,fs);
verifyClass(testCase,issue,'MException')
end

function testDeliveryMustPreserveWitnessAndTiming(testCase)
[s,fit,fs] = fixture();
other = s;
other.pair(:) = "EOG_M2";
weak = other;
weak.sxy(:) = 0;
[prior,issue] = pool_physiology_evidence([s;weak],fit,fs);
assertEmpty(testCase,issue)
[~,issue] = pool_physiology_evidence([s;weak],fit,fs,prior);
verifyEmpty(testCase,issue)
lost = s;
lost.n(1) = 0;
reversed = s;
reversed.sxy = -s.sxy;
shifted = s;
shifted.sxy = circshift(s.sxy,round(.05*fs),2);
absent = s;
absent.sxy(:) = 0;
for w = {lost,reversed,shifted,absent}
    % A new EOG witness cannot replace the original mastoid evidence.
    [~,issue] = pool_physiology_evidence([w{1};other],fit,fs,prior);
    verifyClass(testCase,issue,'MException')
end
end

function testDeliveryMustReproduceSignedCalibration(testCase)
[s,fit,fs] = fixture();
biased = s;
biased.sxy = circshift(s.sxy,-2,2);
[prior,issue] = pool_physiology_evidence(biased,fit,fs);
assertEmpty(testCase,issue)
fit.ecg_calibration = struct('source',"Mastoid",'adjustment_ms',-10);
[~,issue] = pool_physiology_evidence(s,fit,fs,prior);
verifyEmpty(testCase,issue)
% Unchanged samples, half the shift, and an overshoot can all satisfy
% the ordinary 10 ms tolerance, but none reproduce the adjustment.
for samples = [-2 -1 1]
    wrong = s;
    wrong.sxy = circshift(s.sxy,samples,2);
    [~,issue] = pool_physiology_evidence(wrong,fit,fs,prior);
    assertClass(testCase,issue,'MException')
    verifyEqual(testCase,issue.identifier,'pool_physiology_evidence:LostCorroboration')
end
end

function testDeliveryCannotLeaveAShortClinicalEraUncorrected(testCase)
[s,fit,fs] = fixture();
edge = s.time_sec(65)-30;
fit.restarts = table(edge-10,edge,edge-10,edge,'VariableNames', ...
    {'gap_start_sec','gap_end_sec','flat_start_sec','flat_end_sec'});
biased = s;
biased.sxy = circshift(s.sxy,-2,2);
[prior,issue] = pool_physiology_evidence(biased,fit,fs);
assertEmpty(testCase,issue)
fit.ecg_calibration = struct('source',"Mastoid",'adjustment_ms',-10);
[~,issue] = pool_physiology_evidence(s,fit,fs,prior);
verifyEmpty(testCase,issue)
s.sxy(65:end,:) = biased.sxy(65:end,:);
[~,issue] = pool_physiology_evidence(s,fit,fs,prior);
assertClass(testCase,issue,'MException')
verifyEqual(testCase,issue.identifier,'pool_physiology_evidence:LostCorroboration')
end

function testRefitReportsBothGainsAndLossesOnSelectedBlocks(testCase)
[s,fit,fs] = fixture();
eye = s;
eye.pair(:) = "EOG_M2";
original = [s;eye];
original.sxy(1:80,:) = circshift(s.sxy,-4,2);
eye.sxy = circshift(eye.sxy,1,2);
[pool,issue] = pool_physiology_evidence([s;eye],fit,fs);
assertEmpty(testCase,issue)
pool.extended = false;
report = compare_ecg_refit_pool(original,pool,fs);
verifyEqual(testCase,report.selected,pool.blocks.selected)
chosen = report(report.selected,:);
verifyTrue(testCase,all(chosen.comparison=="paired"))
mastoid = chosen.pair=="Mastoid";
verifyTrue(testCase,any(mastoid) && any(~mastoid))
verifyTrue(testCase,all(chosen.before_status(mastoid)=="conflict"))
verifyEqual(testCase,chosen.before_ms,-20*double(mastoid),'AbsTol',1e-10)
verifyEqual(testCase,chosen.after_ms,5*double(~mastoid),'AbsTol',1e-10)
verifyEqual(testCase,chosen.abs_gain_ms,25*double(mastoid)-5,'AbsTol',1e-10)
verifyEqual(testCase,pool.support,["EOG_M2","Mastoid"])
end

function testRefitFlagsUnmatchedOrUnreliableBaseline(testCase)
[s,fit,fs] = fixture();
[pool,issue] = pool_physiology_evidence(s,fit,fs);
assertEmpty(testCase,issue)
pool.extended = false;
original = s;
original.n(1:2) = original.n(1:2)+[1;-1]; % same total, different samples
original.sxy(5:8,:) = -original.sxy(5:8,:);
original.sxy(9:12,:) = 0;
report = compare_ecg_refit_pool(original,pool,fs);
q = report(report.selected,:);
verifyEqual(testCase,q.comparison(1:4),["different samples";"polarity changed";"unresolved";"paired"])
verifyTrue(testCase,all(isnan(q.abs_gain_ms(1:3))))
original.segment(2) = 2;
report = compare_ecg_refit_pool(original,pool,fs);
verifyTrue(testCase,all(report.comparison=="different grid"))
verifyTrue(testCase,all(isnan(report.abs_gain_ms)))
verifyEmpty(testCase,compare_ecg_refit_pool(s,struct('blocks',table()),fs))
end

function testRefitUsesExtendedCountsOnlyForExtendedVerification(testCase)
[s,fit,fs] = fixture();
s.n(1) = 15*fs;
[pool,issue] = pool_physiology_evidence(s,fit,fs);
assertEmpty(testCase,issue)
original = s;
original.fragment_n = zeros(height(s),1);
original.fragment_n(1) = s.n(1);
original.n(1) = 0;
for extended = [false true]
    pool.extended = extended;
    report = compare_ecg_refit_pool(original,pool,fs);
    q = report(report.selected,:);
    verifyEqual(testCase,q.comparison(1)=="paired",extended)
end
verifyEqual(testCase,original.n(1),0)
end

function [s,fit,fs,zero] = fixture(reference)
if nargin==0, reference = "ECG"; end
fs = 200;
fit.usable_sec = [600 5400];
fit.reference = reference;
fit.pair_names = physiology_pairs();
fit.pair_status = repmat("insufficient coverage",numel(fit.pair_names),1);
fit.pair_status(fit.pair_names==reference) = "eligible";
segment = ones(80,1);
time_sec = (630:60:5370)';
pair = repmat("Mastoid",80,1);
n = 60*fs*segment;
zero = 1+round(physiology_search_seconds()*fs);
sx = zeros(80,2*zero-1);
sxx = repmat(n,1,size(sx,2));
sy = zeros(80,1);
syy = n;
sxy = sx;
sxy(:,zero) = .05*n;
polarity = zeros(80,1);
s = table(segment,time_sec,pair,n,sx,sxx,sxy,sy,syy,polarity);
end
