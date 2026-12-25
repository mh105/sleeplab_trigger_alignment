function tests = test_corroborate_physiology
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testPriorityAndAllEligibleModels(testCase)
m = sample("Mastoid",2.010);
e = sample("ECG",2.015);
a = sample("EOG_M2",2.011);
b = sample("EOG_bipolar",2.013);
for rows = {[e;m],[m;e;b;a],[a;b],[e;b],[e;a;b]}
    w = rows{1};
    f = fit_physiology_alignment(w,6000,[]);
    [pairs,order] = physiology_pairs();
    expected = pairs(order(ismember(pairs(order),w.pair)));
    verifyEqual(testCase,f.reference,expected(1))
    verifyEqual(testCase,sort(f.support),sort(expected))
    verifyFalse(testCase,f.review_required)
end
verifyEqual(testCase,fit_physiology_alignment([a;b],6000,[]).reference,"EOG_M2")
verifyEqual(testCase,fit_physiology_alignment([m;e],6000,[]).reference,"Mastoid")
end

function testPartialSupportNeedsTimingAndDistribution(testCase)
m = sample("Mastoid",.2);
a = sample("EOG_M2",.202);
k = [1:4 35:38 92:95];
f = fit_physiology_alignment([m;a(k,:)],6000,[]);
verifyFalse(testCase,f.review_required)
verifyEqual(testCase,f.partial_support,"EOG_M2")
verifyEqual(testCase,f.offset_sec,.2,'AbsTol',1e-10)
mixed = a(k,:);
mixed.peak_r(1:6) = -1;
drifting = a(k,:);
drifting.delay_sec(end-3:end) = drifting.delay_sec(end-3:end)+.012;
for other = {a(1:15,:),a(k(1:9),:),mixed,drifting}
    f = fit_physiology_alignment([m;other{1}],6000,[]);
    verifyEqual(testCase,char(f.review_id),'fit_physiology_alignment:UncorroboratedTiming')
end
% A rejected model is never rehabilitated by selecting favorable windows.
a.peak_r(1:50) = -1;
f = fit_physiology_alignment([m;a],6000,[]);
verifyTrue(testCase,f.review_required)
end

function testECGAsOnlyFullModelIsHeldEvenWithPartialEvidence(testCase)
e = sample("ECG",-.08);
m = sample("Mastoid",-.079);
f = fit_physiology_alignment([e;m(1:6:end,:)],6000,[]);
verifyTrue(testCase,f.review_required)
verifyEqual(testCase,f.partial_support,"Mastoid")
end

function testMastoidWithSmallECGBiasNeedsSimultaneousEOG(testCase)
[m,e,a] = bias();
f = fit_physiology_alignment([m;e;a],6000,[]);
verifyEqual(testCase,f.reference,"Mastoid")
verifyEqual(testCase,f.support,"Mastoid")
verifyEqual(testCase,f.partial_support,"EOG_bipolar")
verifyEqual(testCase,f.offset_sec,-.112,'AbsTol',1e-10)
verifyFalse(testCase,f.review_required)
r = f.corroboration;
verifyEqual(testCase,r.role(r.pair=="ECG"),"ECG bias")
verifyEqual(testCase,r.triples(r.pair=="EOG_bipolar"),height(a))
verifyTrue(testCase,r.witness(r.pair=="EOG_bipolar"))
% A few points, a common beat alias, a disagreement with another scalp
% comparison or no contemporaneous ECG cannot resolve a conflict.
bad = sample("EOG_M2",-.060);
large = e; large.delay_sec = large.delay_sec+.3;
far = e; far.delay_sec = far.delay_sec-.012*far.time_sec/6000;
as_ecg = e(ismember(e.time_sec,a.time_sec),:); as_ecg.pair(:)="EOG_M2";
disjoint = e; disjoint.status(ismember(e.time_sec,a.time_sec))="weak";
for w = {[m;e],[m;e;a(1:6,:)],[m;large;a],[m;far;a],[m;bad;e;a],[m;e;a;as_ecg],[m;disjoint;a]}
    verifyError(testCase,@()fit_physiology_alignment(w{1},6000,[]), ...
        'fit_physiology_alignment:ConflictingEstimates')
end
end

function testPartialContradictionAndRestartCannotBeOverruled(testCase)
[m,e,a] = bias();
a.delay_sec = a.delay_sec+.06;
verifyError(testCase,@()fit_physiology_alignment([m;a],6000,[]), ...
    'fit_physiology_alignment:ConflictingEstimates')
[m,e,a] = bias();
restart = table(2950,3050,2950,3050,'VariableNames', ...
    {'gap_start_sec','gap_end_sec','flat_start_sec','flat_end_sec'});
w = [m;e;a];
w(abs(w.time_sec-3000)<50,:) = [];
verifyError(testCase,@()fit_physiology_alignment(w,6000,[],[0 6000],[],restart), ...
    'fit_physiology_alignment:ConflictingEstimates')
end

function testDeliveryCannotLoseOrChangeSupport(testCase)
[m,e,a] = bias();
before = [m;e;a];
f = fit_physiology_alignment(before,6000,[]);
after = before;
after.delay_sec = before.delay_sec-physiology_delay(f,before.time_sec);
[d,~,issue] = verify_physiology_alignment(before,after,f,6000,[]);
verifyEmpty(testCase,issue)
verifyTrue(testCase,any(d.corroboration.witness))
after.status(after.pair=="EOG_bipolar")="weak";
[~,~,issue] = verify_physiology_alignment(before,after,f,6000,[]);
verifyNotEmpty(testCase,issue)
e.delay_sec = m.delay_sec+.002;
before = [m;e]; f = fit_physiology_alignment(before,6000,[]);
after = before; after.delay_sec(:)=0;
for lose = [false true]
    if lose
        after.peak_r(after.pair=="ECG")=-1;
    else
        after.delay_sec(after.pair=="ECG")=.04;
    end
    [~,~,issue] = verify_physiology_alignment(before,after,f,6000,[]);
    if lose
        verifyEqual(testCase,issue.identifier,'verify_physiology_alignment:LostCorroboration')
    else
        verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:ConflictingEstimates')
    end
end
end

function [m,e,a] = bias()
m = sample("Mastoid",-.112);
e = sample("ECG",-.093);
e.delay_sec = e.delay_sec-.011*e.time_sec/6000;
a = sample("EOG_bipolar",-.111);
a = a([4:9 35:40 86:91],:);
end

function w = sample(name,offset)
time_sec = (30:60:5999)';
pair = repmat(name,100,1);
delay_sec = offset+.04*time_sec/6000;
peak_r = 0.6*ones(100,1);
status = repmat("accepted",100,1);
w = table(time_sec,pair,delay_sec,peak_r,status);
end

function testExceptionRequiresDirectConflictAndStableSharedVotes(testCase)
m = sample("Mastoid",0);
e = sample("ECG",.012);
a = sample("EOG_M2",-.005);
% The two ECG comparisons disagree only for EOG. This is not evidence
% for overriding the ECG versus Mastoid limit.
verifyError(testCase,@()fit_physiology_alignment([m;e;a],6000,[]), ...
    'fit_physiology_alignment:ConflictingEstimates')
e.delay_sec = m.delay_sec+.02;
a.delay_sec = m.delay_sec;
b = sample("EOG_bipolar",.010);
% A neutral EOG comparison need not vote for either candidate.
f = fit_physiology_alignment([m;e;a;b],6000,[]);
verifyFalse(testCase,f.review_required)
verifyEqual(testCase,f.corroboration.role(3),"ECG bias")
% A strong global sign majority cannot stand in for stable polarity
% on the small subset where all three measurements coincide.
m.status(1:2:end)="weak";
e.status(4:4:end)="weak";
a.peak_r(2:4:34)=-1;
verifyError(testCase,@()fit_physiology_alignment([m;e;a],6000,[]), ...
    'fit_physiology_alignment:ConflictingEstimates')
end

function testDeliveryMustPreserveTheOriginalEOGWitness(testCase)
m = sample("Mastoid",0);
e = sample("ECG",.020);
a = sample("EOG_M2",0);
b = sample("EOG_bipolar",.010);
before = [m;e;a;b];
fit = fit_physiology_alignment(before,6000,[]);
after = before;
after.delay_sec = before.delay_sec-physiology_delay(fit,before.time_sec);
after.delay_sec(after.pair=="EOG_M2")=.010;
after.delay_sec(after.pair=="EOG_bipolar")=0;
verifyError(testCase,@()verify_physiology_alignment(before,after,fit,6000,[]), ...
    'verify_physiology_alignment:LostCorroboration')
end

function testDeliveryChecksAbsoluteAgreementAgain(testCase)
before = [sample("Mastoid",0);sample("ECG",.014)];
fit = fit_physiology_alignment(before,6000,[]);
after = before;
after.delay_sec(:)=0;
after.delay_sec(after.pair=="ECG")=.028;
verifyError(testCase,@()verify_physiology_alignment(before,after,fit,6000,[]), ...
    'fit_physiology_alignment:ConflictingEstimates')
end
