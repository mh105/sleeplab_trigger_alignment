function tests = test_select_drift_evidence
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testEyeWindowsCanSupportDeceleration(testCase)
p = example();
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"accepted",p.reason)
verifyEqual(testCase,p.width_sec,10)
verifyEqual(testCase,p.pair,"EOG_M2")
verifyEqual(testCase,p.fit.zone(1:2),[330 630],'AbsTol',.5)
verifyEqual(testCase,p.fit.zone(3),-.040,'AbsTol',.0002)
verifyEmpty(testCase,p.corroborating_pairs)
end

function testMastoidPreferredEvenWhenEyeProposedChange(testCase)
p = example();
for width = [10 20]
    eye = p.("windows"+width);
    mastoid = eye;
    mastoid.pair(:) = "Mastoid";
    mastoid.peak_r(:) = -.7;
    mastoid.delay_sec = mastoid.delay_sec+.007;
    p.("windows"+width) = [eye;mastoid];
end
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"accepted",p.reason)
verifyEqual(testCase,p.pair,"Mastoid")
verifyEqual(testCase,p.width_sec,10)
verifyEqual(testCase,p.corroborating_pairs,"EOG_M2")
verifyTrue(testCase,all(p.before.pair=="Mastoid"))
% The preferred pair cannot overrule a well-supported contradictory shape.
p.windows10.delay_sec(p.windows10.pair=="EOG_M2") = .32;
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"review")
verifyFalse(testCase,p.allow_retention)
end

function testQrsPrecisionBeforeBipolarAndLongerEcgWindows(testCase)
p = example();
p.candidate.pair = "Mastoid";
for width = [10 20]
    w = p.("windows"+width);
    w.pair(:) = "EOG_bipolar";
    ecg = w;
    ecg.pair(:) = "ECG";
    mastoid = w;
    mastoid.pair(:) = "Mastoid";
    mastoid.status(:) = "bad signal";
    p.("windows"+width) = [w;ecg;mastoid];
end
t = (1:2:959)';
y = .32+1e-5*t-.04*max(0,min(1,(t-330)/300));
p.beats = table(t,y,repmat("accepted",size(t)),ones(size(t)), ...
    'VariableNames',{'time_sec','delay_sec','status','peak_r'});
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"accepted",p.reason)
verifyEqual(testCase,p.pair,"ECG")
verifyEqual(testCase,p.width_sec,.25)
verifyEqual(testCase,p.corroborating_pairs,"EOG_bipolar")
end

function testDifferentPairWithFixedBiasCorroboratesOnlyOnce(testCase)
p = example();
for width = [10 20]
    w = p.("windows"+width);
    other = w;
    other.pair(:) = "EOG_bipolar";
    other.delay_sec = other.delay_sec+.012;
    p.("windows"+width) = [w;other];
end
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"accepted",p.reason)
verifyEqual(testCase,p.corroborating_pairs,"EOG_bipolar")
end

function testReliableOrdinarySignalVetoesApparentRamp(testCase)
p = example();
p.beats = p.windows10;
p.beats.delay_sec = .37+1e-5*p.beats.time_sec;
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"review")
verifyFalse(testCase,p.allow_retention)
end

function testSparseButAccurateSecondPairCanConfirmKnots(testCase)
p = example();
% One accepted window in four. Its ramp beats the jump and line but
% fewer than five estimates land in each half of the transition.
w = p.windows10(1:4:end,:);
w.pair(:) = "EOG_bipolar";
p.windows10 = [p.windows10;w];
p = select_drift_evidence(p);
model = p.models(p.pairs=="EOG_bipolar" & p.widths==10);
verifyTrue(testCase,model.corroboration_only,model.reason)
verifyEqual(testCase,model.status,"review")
verifyEqual(testCase,p.status,"accepted",p.reason)
verifyEqual(testCase,p.corroborating_pairs,"EOG_bipolar")
end

function testInteriorDisagreementDespiteMatchingFlanks(testCase)
p = example();
% A second signal has the same net change on the flanks, but is flat
% inside the proposed zone. It cannot identify knots on its own.
t = [100;150;200;250;(350:40:610)';700;750;800;850];
y = .4+1e-5*t-.02*(t>=330)-.02*(t>630);
p.beats = table(t,y,repmat("accepted",size(t)),ones(size(t)), ...
    'VariableNames',{'time_sec','delay_sec','status','peak_r'});
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"review")
verifyFalse(testCase,p.allow_retention)
end

function testDisagreeingEyesAndBeats(testCase)
p = example();
p.beats = p.windows10;
p.beats.delay_sec = .7-p.beats.delay_sec;
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"review")
end

function testNeverRecoverUnobservedChange(testCase)
p = example();
p.windows10.status(:) = "bad signal";
p.windows20.status(:) = "weak";
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"review")
end

function testOneSidedLineCannotDismissChange(testCase)
p = example();
for width = [10 20]
    w = p.("windows"+width);
    p.("windows"+width) = w(w.time_sec<320,:);
end
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"review")
end

function testJumpWithSameEndpointsVetoesRamp(testCase)
p = example();
t = (5:955)';
p.beats = table(t,.32+1e-5*t-.04*(t>480),repmat("accepted",size(t)),ones(size(t)), ...
    'VariableNames',{'time_sec','delay_sec','status','peak_r'});
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"review")
end

function testInconsistentLocalPolarity(testCase)
p = example();
p.windows10.peak_r(1:2:end) = -.7;
p.windows20.peak_r(1:2:end) = -.7;
p = select_drift_evidence(p);
verifyEqual(testCase,p.status,"review")
end

function p = example()
p.candidate = struct('pair',"EOG_M2",'contrast_sec',-.040,'center_sec',480);
for width = [10 20]
    t = (10:width:950)';
    y = .32+1e-5*t-.04*max(0,min(1,(t-330)/300));
    p.("windows"+width) = table(t,y,repmat("accepted",size(t)),repmat("EOG_M2",size(t)), ...
        .7*ones(size(t)),'VariableNames',{'time_sec','delay_sec','status','pair','peak_r'});
end
p.beats = p.windows10([],:);
end
