function tests = test_unstable_ecg_regions
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
% Two remote ECG conflicts. Only weak, isolated mastoid and EOG peaks
% remain in their neighborhoods. EOG lacks the first tenth of the night.
time_sec = repelem((30:60:11999)',3);
pair = repmat(["Mastoid";"EOG_M2";"ECG"],200,1);
segment = ones(size(time_sec));
delay_sec = -.2+3e-6*time_sec;
minute = floor(time_sec/60);
ecg = pair=="ECG";
distance = min(abs(minute-50),abs(minute-150));
delay_sec(ecg & distance<=1) = delay_sec(ecg & distance<=1)+.105;
status = repmat("accepted",size(pair));
status(~ecg & distance<=8) = "weak";
status(pair=="EOG_M2" & minute<20) = "bad signal";
peak_r = -.4*segment;
peak_r(status=="weak") = -.12;
peak_r(ecg & mod(minute,2)==1) = .4;
competitor = .04*segment;
nearby_peak = .06*segment;
w = table(time_sec,segment,pair,delay_sec,peak_r,competitor,nearby_peak,status);
fit = fit_physiology_alignment(w,12000,[]);
fit.trigger_mode = "continuous";
testCase.TestData.w = w;
testCase.TestData.fit = fit;
testCase.TestData.localEOG = pair=="EOG_M2" & abs(minute-150)<=8;
end

function testCorroboratedMastoidKeepsECGWarning(testCase)
w = testCase.TestData.w;
fit = testCase.TestData.fit;
verifyEqual(testCase,fit.reference,"Mastoid")
verifyEqual(testCase,fit.partial_support,"EOG_M2")
verifyEqual(testCase,fit.pair_failure_id(fit.pair_names=="ECG"), ...
    "fit_physiology_alignment:UnstablePolarity")
[regions,issue,checks] = physiology_region_checks(w,fit,1);
verifyEmpty(testCase,issue)
verifyNotEmpty(testCase,checks)
verifyEqual(testCase,height(checks),6)
verifyTrue(testCase,all(checks.supported & checks.witness=="EOG_M2"))
verifyWarning(testCase,@()physiology_region_checks(w,fit,1), ...
    'physiology_region_checks:UnstableECG')
ecg = regions(regions.pair=="ECG" & regions.kind=="segment",:);
verifyEqual(testCase,ecg.status,"review")
verifyEqual(testCase,ecg.n,200)
verifyFalse(testCase,any(regions.is_failure))
end

function testEachConflictNeedsUnambiguousLocalEvidence(testCase)
w = testCase.TestData.w;
fit = testCase.TestData.fit;
local = testCase.TestData.localEOG;
% Keep nearby mastoid data, the first cluster and distant EOG unchanged.
bad = w; bad.status(local) = "bad signal"; expectFailure(testCase,bad,fit)
bad = w; bad.competitor(local) = .10; expectFailure(testCase,bad,fit)
bad = w; bad.nearby_peak(local) = .11; expectFailure(testCase,bad,fit)
bad = w; bad.peak_r(local) = -.079; expectFailure(testCase,bad,fit)
bad = w; bad.delay_sec(local) = bad.delay_sec(local)+.10; expectFailure(testCase,bad,fit)
bad = w; bad.status(local & ~ismember(floor(w.time_sec/60),[149 151])) = "bad signal";
expectFailure(testCase,bad,fit)
end

function testNoBorrowingAcrossClinicalOrTriggerBreaks(testCase)
w = testCase.TestData.w;
fit = testCase.TestData.fit;
% Three or more nearby EOG observations are just before the break.
cut = 149*60;
w.status(testCase.TestData.localEOG & w.time_sec>=cut) = "bad signal";
[~,issue] = physiology_region_checks(w,fit,1);
verifyEmpty(testCase,issue)
restart = fit;
restart.restarts = table(cut,0,'VariableNames',{'gap_end_sec','shift_sec'});
expectFailure(testCase,w,restart)
w.segment(w.time_sec>=cut) = 2;
[~,issue] = physiology_region_checks(w,fit,2);
verifyNotEmpty(testCase,issue)
end

function testDisjointTimesDoNotConfirmTheClock(testCase)
w = testCase.TestData.w;
fit = testCase.TestData.fit;
even = mod(floor(w.time_sec/60),2)==0;
w.status(w.pair=="EOG_M2" & even | w.pair=="Mastoid" & ~even) = "bad signal";
expectFailure(testCase,w,fit)
end

function testOnlyContinuousCorroboratedMastoidWithUnstableECG(testCase)
w = testCase.TestData.w;
fit = testCase.TestData.fit;
fit.trigger_mode = "leading";
expectFailure(testCase,w,fit)
alone = w(w.pair~="EOG_M2",:);
fit = fit_physiology_alignment(alone,12000,[]);
fit.trigger_mode = "continuous";
verifyTrue(testCase,fit.review_required)
expectFailure(testCase,alone,fit)
% A stable ECG with local errors still blocks, whether it qualifies as
% a full fit or fails the recording-wide prediction limit.
w.peak_r(w.pair=="ECG") = .4;
fit = fit_physiology_alignment(w,12000,[]);
fit.trigger_mode = "continuous";
verifyTrue(testCase,ismember("ECG",fit.support))
expectFailure(testCase,w,fit)
more = w.pair=="ECG" & ismember(floor(w.time_sec/60),52:58);
w.delay_sec(more) = w.delay_sec(more)+.105;
fit = fit_physiology_alignment(w,12000,[]);
fit.trigger_mode = "continuous";
verifyEqual(testCase,fit.pair_failure_id(fit.pair_names=="ECG"), ...
    "fit_physiology_alignment:PoorPrediction")
expectFailure(testCase,w,fit)
end

function testDeliveryRechecksOriginalConflicts(testCase)
w = testCase.TestData.w;
fit = testCase.TestData.fit;
[~,issue,checks] = physiology_region_checks(w,fit,1);
assertEmpty(testCase,issue)
prior = struct('windows',w,'checks',checks,'corroboration',fit.corroboration);
after = w;
after.delay_sec = w.delay_sec-physiology_delay(fit,w.time_sec);
[~,issue] = physiology_region_checks(after,fit,1,true,prior);
verifyEmpty(testCase,issue)
bad = after;
bad.peak_r(testCase.TestData.localEOG) = .12;
expectFailure(testCase,bad,fit,true,prior)
lost = prior;
lost.corroboration.role(lost.corroboration.pair=="EOG_M2") = "unused";
expectFailure(testCase,after,fit,true,lost)
% Losing the ECG peaks cannot hide a simultaneous loss of EOG support.
bad.status(bad.pair=="ECG") = "weak";
bad.status(testCase.TestData.localEOG) = "bad signal";
expectFailure(testCase,bad,fit,true,prior)
[r,~,c] = physiology_region_checks(bad,fit,1,true,prior);
verifyTrue(testCase,any(r.is_failure & r.pair=="ECG" & r.kind=="segment"))
verifyEqual(testCase,c.time_sec,checks.time_sec)
end

function expectFailure(testCase,w,fit,varargin)
[~,issue] = physiology_region_checks(w,fit,1,varargin{:});
assertNotEmpty(testCase,issue)
verifyEqual(testCase,issue.identifier,'physiology_region_checks:InconsistentTiming')
end
