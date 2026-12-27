function tests = test_secondary_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testOverlappingProbesRetainPrimaryClock(testCase)
[p,w,clock] = fixture();
[fit,p,issue] = fit_recording_drift(w,clock,p,"continuous");
assertEmpty(testCase,issue)
verifyEqual(testCase,fit.reference,"Mastoid")
verifyEqual(testCase,[fit.offset_sec fit.drift_sec_per_sec],[0 0],'AbsTol',1e-12)
verifyEmpty(testCase,fit.zones)
for k = 1:2
    verifyEqual(testCase,p{k}.status,"retained")
    q = p{k}.retention;
    verifyEqual(testCase,q.max_abs_sec,.016,'AbsTol',1e-12)
    assertNotEmpty(testCase,q.secondary)
    verifyEqual(testCase,q.secondary.interval_sec,60*[32 59])
    verifyEqual(testCase,q.secondary.max_abs_sec,.013,'AbsTol',1e-12)
    verifyEqual(testCase,sort(q.secondary.witnesses(:)),["EOG_bipolar";"Mastoid"])
end
end

function testPrimaryAndLeadingNeverExempt(testCase)
[p,w,clock,fit] = fixture();
verifyError(testCase,@()fit_recording_drift(w,clock,p,"leading"), ...
    'fit_physiology_alignment:UnresolvedChange')
for k = 1:2
    p{k}.candidate.pair = "Mastoid";
    p{k}.contrasts = p{k}.candidate;
end
w.delay_sec(w.pair=="Mastoid" & disputed(w)) = -.016;
mustStop(testCase,p,w,fit)
end

function testOriginalContrastFlanksAndGapsStillFail(testCase)
[p,w,~,fit] = fixture();
bad = p;
bad{1}.contrasts.contrast_sec = -.0151;
mustStop(testCase,bad,w,fit)
% Positive and negative errors can each be small while the change in
% the median between the two flanks exceeds 15 ms.
bad = w;
bad.delay_sec(w.pair=="EOG_M2" & w.local_sec>=32*60 & w.local_sec<37*60) = .006;
bad.delay_sec(w.pair=="EOG_M2" & w.local_sec>=43*60 & w.local_sec<48*60) = -.016;
mustStop(testCase,p,bad,fit)
bad = w;
bad.status(w.pair=="EOG_M2" & w.local_sec>=36*60 & w.local_sec<40*60) = "weak";
mustStop(testCase,p,bad,fit)
end

function testHeldOutPredictionAndCoverageRequired(testCase)
[p,w,~,fit] = fixture();
w.delay_sec(w.pair=="EOG_M2" & disputed(w)) = -.0181;
mustStop(testCase,p,w,fit)
% Removing the disputed span now leaves a gap over 20% of usable time.
[p,w,~,fit] = fixture(120);
mustStop(testCase,p,w,fit)
end

function testIsolatedM2PeakHasThreeDirectComparisons(testCase)
[p,w,clock] = m2Fixture();
[fit,p,issue] = fit_recording_drift(w,clock,p,"continuous");
assertEmpty(testCase,issue)
verifyEqual(testCase,fit.reference,"Mastoid")
verifyEqual(testCase,[fit.offset_sec fit.drift_sec_per_sec],[0 0],'AbsTol',1e-12)
verifyEmpty(testCase,fit.zones)
for k = 1:2
    q = p{k}.retention.secondary;
    verifyTrue(testCase,q.m2_warning)
    verifyEqual(testCase,q.max_abs_sec,.0156,'AbsTol',1e-12)
    verifyEqual(testCase,q.peak_support_sec.time_sec,[44.5;45.5]*60)
    verifyEqual(testCase,q.peak_support_sec.ECG,[.002;.002],'AbsTol',1e-12)
    verifyEqual(testCase,sort(q.witnesses(:)),["EOG_bipolar";"Mastoid"])
end
[after,issue] = verify_retained_drift(p,w,fit,w);
assertEmpty(testCase,issue)
verifyTrue(testCase,after{1}.retention_delivery.secondary.m2_warning)
end

function testM2WarningRequiresLocalAgreementAndRecovery(testCase)
[p,w,~,fit] = m2Fixture();
peak = w.time_sec==44.5*60;
for pair = ["ECG" "Mastoid" "EOG_bipolar"]
    bad = w;
    bad.status(peak & w.pair==pair) = "weak";
    mustStop(testCase,p,bad,fit)
end
% Pairwise disagreement can be present inside the absolute clock limit.
bad = w;
bad.delay_sec(peak & w.pair=="ECG") = .012;
bad.delay_sec(peak & w.pair=="Mastoid") = -.005;
mustStop(testCase,p,bad,fit)
% A longer excursion lacks recovery within the allowed 180 s.
bad = w;
bad.delay_sec(w.pair=="EOG_M2" & w.time_sec==46.5*60) = -.0186;
bad.status(w.pair=="ECG" & w.time_sec==46.5*60) = "accepted";
mustStop(testCase,p,bad,fit)
bad = p;
bad{1}.polarity = 0;
mustStop(testCase,bad,w,fit)
fit.secondary_ecg = struct('global_check',true);
mustStop(testCase,p,w,fit)
end

function testM2WarningRechecksEvidenceAtDelivery(testCase)
[p,w,~,fit] = m2Fixture();
[p,issue] = verify_retained_drift(p,w,fit);
assertEmpty(testCase,issue)
ecg = w.pair=="ECG" & w.time_sec==45.5*60;
bad = w;
bad.status(ecg) = "unconfirmed";
mustStop(testCase,p,w,fit,bad)
bad = w;
bad.peak_r(ecg) = -.7;
mustStop(testCase,p,w,fit,bad)
bad = w;
bad.delay_sec(ecg) = -.016;
mustStop(testCase,p,w,fit,bad)
% Still within 15 ms of both scalp comparisons, but 16 ms from its own
% original +2 ms observation. A sparse ECG has no flanks to expose this.
bad.delay_sec(ecg) = -.014;
mustStop(testCase,p,w,fit,bad)
bad = p;
bad{1}.after10.status(bad{1}.after10.pair=="EOG_bipolar") = "weak";
mustStop(testCase,bad,w,fit,w)
end

function [p,w,clock,fit] = m2Fixture()
[p,w,clock,fit] = fixture();
% A 3 ms recording-wide difference leaves an isolated 15.6 ms error.
% ECG agrees directly at both peaks but lacks dense fine-grid coverage.
w.delay_sec(w.pair=="EOG_M2" & disputed(w)) = -.0186;
ecg = w.pair=="ECG" & disputed(w);
w.status(ecg) = "accepted";
w.delay_sec(ecg) = .002;
for k = 1:2
    p{k}.after10 = p{k}.windows10;
    p{k}.after20 = p{k}.windows20;
end
end

function testLocalSupportCannotBeInferredFromFullFits(testCase)
[p,w,~,fit] = fixture();
for pair = ["Mastoid" "EOG_bipolar"]
    bad = w;
    bad.status(w.pair==pair & w.local_sec>=32*60 & w.local_sec<59*60) = "weak";
    mustStop(testCase,p,bad,fit)
end
% A second comparison reproducing the local excursion is a veto.
bad = w;
bad.delay_sec(w.pair=="EOG_bipolar" & disputed(w)) = -.016;
mustStop(testCase,p,bad,fit)
end

function testFineCoverageAndAgreementRequired(testCase)
[p,w,~,fit] = fixture();
missing = p;
conflict = p;
opposite = p;
for k = 1:2
    for field = ["windows10" "windows20"]
        fine = p{k}.(field);
        rows = fine.pair=="EOG_bipolar";
        missing{k}.(field).status(rows) = "weak";
        conflict{k}.(field).delay_sec(rows & disputed(fine)) = -.016;
        opposite{k}.(field).peak_r(rows) = -.7;
    end
end
mustStop(testCase,missing,w,fit)
mustStop(testCase,conflict,w,fit)
mustStop(testCase,opposite,w,fit)
end

function testSmallerCorroboratedExcursionStillBlocksException(testCase)
[p,w,~,fit] = fixture();
% A 10 ms change clears the absolute limit but supports the excursion.
bad = w;
bad.delay_sec(w.pair=="Mastoid" & disputed(w)) = -.010;
mustStop(testCase,p,bad,fit)
merged = p{1}.candidate;
merged.pair(:) = "EOG_bipolar";
p{1}.contrasts = [p{1}.contrasts;merged];
mustStop(testCase,p,w,fit)
end

function testDeliveredResidualUsesFrozenDifferenceOfClocks(testCase)
[p,w,fit,a] = deliveryFixture(testCase);
[out,issue] = verify_retained_drift(p,w,fit,a);
assertEmpty(testCase,issue)
for k = 1:2
    q = out{k}.retention_delivery;
    verifyEqual(testCase,q.max_abs_sec,[.016 .016],'AbsTol',1e-10)
    verifyEqual(testCase,q.secondary.witnesses,p{k}.retention.secondary.witnesses)
end
% A new error on top of the expected −3 ms lead bias still blocks export.
% Both −16 and +11 ms are within 15 ms of −3 ms, but differ by 27 ms.
a.delay_sec(a.pair=="EOG_M2" & disputed(a)) = .011;
mustStop(testCase,p,w,fit,a)
a.delay_sec(a.pair=="EOG_M2" & disputed(a)) = -.0181;
mustStop(testCase,p,w,fit,a)
end

function testDeliveryCannotSwapCorroboratingMethods(testCase)
[p,w,fit,a] = deliveryFixture(testCase);
% Even an apparently perfect new ECG comparison cannot take the place of
% the original bipolar EOG evidence. Both fine and ordinary grids matter.
bad = a;
bad.status(bad.pair=="EOG_bipolar") = "unconfirmed";
bad.status(bad.pair=="ECG") = "accepted";
mustStop(testCase,p,w,fit,bad)
for k = 1:2
    for field = ["after10" "after20"]
        fine = p{k}.(field);
        fine.status(fine.pair=="EOG_bipolar") = "weak";
        fine.status(fine.pair=="ECG") = "accepted";
        p{k}.(field) = fine;
    end
end
mustStop(testCase,p,w,fit,a)
end

function testOriginalPeaksAndGridMustSurviveDelivery(testCase)
[p,w,fit,a] = deliveryFixture(testCase);
lost = a;
lost.status(a.pair=="EOG_M2" & a.local_sec==44.5*60) = "weak";
mustStop(testCase,p,w,fit,lost)
extra = a;
extra.delay_sec(a.pair=="EOG_M2" & a.local_sec==43.5*60) = -.016;
mustStop(testCase,p,w,fit,extra)
% Intact 20 s measurements cannot replace the selected 10 s grid.
p{1}.after10.status(p{1}.after10.pair=="Mastoid") = "weak";
mustStop(testCase,p,w,fit,a)
end

function testDeliveryRepeatsLocalAgreementAndPolarityChecks(testCase)
[p,w,fit,a] = deliveryFixture(testCase);
bad = a;
bad.delay_sec(bad.pair=="Mastoid" & disputed(bad)) = -.020;
mustStop(testCase,p,w,fit,bad)
conflict = p;
flipped = p;
for k = 1:2
    for field = ["after10" "after20"]
        fine = p{k}.(field);
        rows = fine.pair=="EOG_bipolar";
        conflict{k}.(field).delay_sec(rows & disputed(fine)) = -.020;
        flipped{k}.(field).peak_r(rows) = -.7;
    end
end
mustStop(testCase,conflict,w,fit,a)
mustStop(testCase,flipped,w,fit,a)
end

function testNoNewExemptionAtDelivery(testCase)
[p,w,~,fit] = fixture();
w.delay_sec(w.pair=="EOG_M2" & disputed(w)) = -.014;
[p,issue] = verify_retained_drift(p,w,fit);
assertEmpty(testCase,issue)
verifyEmpty(testCase,p{1}.retention.secondary)
a = w;
a.delay_sec(a.pair=="EOG_M2" & disputed(a)) = -.016;
mustStop(testCase,p,w,fit,a)
end

function [p,w,fit,a] = deliveryFixture(testCase)
% Use a nonzero clock here so accidental subtraction of the entire original
% fit from a delivered residual is detectable.
[p,w,clock] = fixture();
advance = @(t) .65+9e-6*t;
a = w;
w.delay_sec = w.delay_sec+advance(w.time_sec);
for k = 1:2
    for width = [10 20]
        fine = p{k}.("windows"+width);
        p{k}.("after"+width) = fine;
        fine.delay_sec = fine.delay_sec+advance(fine.time_sec);
        p{k}.("windows"+width) = fine;
    end
end
[fit,p,issue] = fit_recording_drift(w,clock,p,"continuous");
assertEmpty(testCase,issue)
end

function mustStop(testCase,p,w,fit,varargin)
[~,issue] = verify_retained_drift(p,w,fit,varargin{:});
assertNotEmpty(testCase,issue)
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:UnresolvedChange')
end

function [p,w,clock,fit] = fixture(minutes)
if nargin==0, minutes = 240; end
duration = 60*minutes;
clock = struct('start_sec',0,'duration_sec',duration,'usable_sec',[0 duration]);
w = samples((30:60:duration-30)');
w.local_sec = w.time_sec;
w.segment = ones(height(w),1);
fit = fit_physiology_alignment(w,duration,[]);
fit.trigger_mode = "continuous";
p = cell(1,2);
centers = 60*[40 51];
changes = [-.013 .013];
for k = 1:2
    c = table(1,"EOG_M2",centers(k),changes(k),'VariableNames', ...
        {'segment','pair','center_sec','contrast_sec'});
    limits = centers(k)+[-480 480];
    p{k} = struct('candidate',c,'contrasts',c,'status',"review", ...
        'allow_retention',true,'reason',"Unresolved local change", ...
        'interval_sec',limits,'regular_width_sec',60,'polarity',1);
    for width = [10 20]
        pad = width/2+3;
        t = (width/2:width:duration-width/2)';
        fine = samples(t(t-pad>=limits(1) & t+pad<=limits(2)));
        p{k}.("windows"+width) = fine;
    end
end
end

function w = samples(t)
pairs = physiology_pairs();
time_sec = repelem(t,numel(pairs));
pair = repmat(pairs(:),numel(t),1);
status = repmat("accepted",size(time_sec));
status(pair=="ECG" & time_sec>=32*60 & time_sec<59*60) = "weak";
peak_r = .7*ones(size(time_sec));
delay_sec = zeros(size(time_sec));
w = table(time_sec,pair,status,peak_r,delay_sec);
w.delay_sec(pair=="EOG_M2") = -.003;
w.delay_sec(pair=="EOG_M2" & disputed(w)) = -.016;
end

function inside = disputed(w)
inside = w.time_sec>=44*60 & w.time_sec<46*60;
end
