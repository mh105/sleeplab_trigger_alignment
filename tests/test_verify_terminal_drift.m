function tests = test_verify_terminal_drift
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testOneSidedTail(testCase)
[a,b,e,w] = fixture();
b.status(b.time_sec>=e(end)-60) = "edge";
for n = [2 3 4]
    edges = [e(1:n-1) e(end)];
    [s,issue,confirmed] = verify_terminal_drift(a,b,edges,20,"Mastoid",w);
    verifyEmpty(testCase,issue)
    verifyTrue(testCase,all(s.source=="Mastoid" & s.status=="verified"))
    verifyTrue(testCase,all(confirmed.pair=="Mastoid"))
    verifyEqual(testCase,s.region(s.level==1),["before";"onset";"interior";"tail"])
    if n==4
        verifyEqual(testCase,s.region(end),"after")
    else
        verifyEqual(testCase,s.region(end),"tail")
    end
end
end

function testBorrowOnlySecondaryBoundaries(testCase)
[a,b,e,w] = sparse_boundaries();
[s,issue,confirmed] = verify_terminal_drift(a,b,e,20,"Mastoid",w);
verifyEmpty(testCase,issue)
verifyTrue(testCase,all(s.status=="verified"))
verifyTrue(testCase,all(confirmed.pair=="Mastoid"))
secondary = s(s.level==2,:);
verifyEqual(testCase,secondary.source,["ECG";"Mastoid";"Mastoid";"ECG";"ECG"])
verifyEqual(testCase,secondary.bias_sec,w.bias_sec*[1;0;0;1;1])
verifyEqual(testCase,secondary.median_sec(end),.0035,'AbsTol',1e-10)
verifyError(testCase,@() verify_terminal_drift(a,b,e,20,"Mastoid",[]), ...
    'verify_terminal_drift:InsufficientEvidence')
% A corroborator's bias cannot be learned or updated after delivery.
w.bias_sec = 0;
verifyError(testCase,@() verify_terminal_drift(a,b,e,20,"Mastoid",w), ...
    'verify_terminal_drift:InsufficientEvidence')
end

function testWitnessNeedsOriginalTimesSignAndStableFlanks(testCase)
[a,b,e,w] = sparse_boundaries();
change = b.pair=="ECG" & abs(b.time_sec-e(3))<=40;
reversed = b; reversed.peak_r(change) = -reversed.peak_r(change);
new = b; new.time_sec(change) = new.time_sec(change)+.02;
shifted = b; shifted.delay_sec(b.pair=="ECG" & b.time_sec>e(3)) = w.bias_sec+.006;
for bad = {reversed,new,shifted}
    [~,issue] = verify_terminal_drift(a,bad{1},e,20,"Mastoid",w);
    verifyNotEmpty(testCase,issue)
end
% Reject new peaks even if the delivered values coincide exactly.
a.status(change) = "weak";
[~,issue] = verify_terminal_drift(a,b,e,20,"Mastoid",w);
verifyNotEmpty(testCase,issue)
end

function testDisagreementCannotBeWaived(testCase)
[a,b,e,w] = sparse_boundaries();
% Even one inaccurate original mastoid on the sparse after flank matters.
b.delay_sec(b.pair=="Mastoid" & b.time_sec==2200) = -.021;
[s,issue] = verify_terminal_drift(a,b,e,20,"Mastoid",w);
verifyNotEmpty(testCase,issue)
verifyEqual(testCase,s.status(end),"residual delay")
verifyTrue(testCase,all(s.source=="Mastoid"))
end

function testKeepPreselectedSourcesAndBias(testCase)
[a,b,e,w] = sparse_boundaries();
plan = verify_terminal_drift(a,b,e,20,"Mastoid",w);
[s,issue] = verify_terminal_drift(a,b,e,20,"Mastoid",w,plan);
verifyEmpty(testCase,issue)
verifyEqual(testCase,s.source,plan.source)
% An alternate pair is not a replacement for lost original support.
a.pair(a.pair=="ECG") = "EOG_M2";
b.pair(b.pair=="ECG") = "EOG_M2";
w.pair = "EOG_M2";
[~,issue] = verify_terminal_drift(a,b,e,20,"Mastoid",w,plan);
verifyNotEmpty(testCase,issue)
w.bias_sec = .9;
verifyError(testCase,@()verify_terminal_drift(a,b,e,20,"Mastoid",w), ...
    'verify_terminal_drift:InvalidWitness')
end

function testMissingSecondaryOnsetDoesNotHideFlankDrift(testCase)
[a,b,e,w] = fixture();
% Both mastoid flanks are present and each is within the absolute limits.
% A missing onset must not suppress the same-comparison change check.
a.status(a.pair=="Mastoid" & abs(a.time_sec-e(2))<=40) = "weak";
b.delay_sec(b.pair=="Mastoid" & b.time_sec>e(3) & b.time_sec<=e(3)+120) = .006;
[s,issue] = verify_terminal_drift(a,b,e,20,"Mastoid",w);
verifyEqual(testCase,issue.identifier,'verify_terminal_drift:ResidualChange')
verifyEqual(testCase,s.status(end),"residual change")
end

function testSecondaryThroughEnd(testCase)
[a,b,e,w] = fixture();
% A secondary slope may persist to the end of the recording as well.
a.status(a.pair=="Mastoid" & abs(a.time_sec-e(2))<=40) = "weak";
[s,issue] = verify_terminal_drift(a,b,e([1 2 4]),20,"Mastoid",w);
verifyEmpty(testCase,issue)
verifyEqual(testCase,s.source(s.level==2),["Mastoid";"ECG";"Mastoid";"Mastoid"])
verifyEqual(testCase,s.region(end),"tail")
end

function testFirstOnsetInteriorAndTailCannotBeBorrowed(testCase)
[a,b,e,w] = fixture();
t = a.time_sec;
for missing = {abs(t-e(1))<=40, t>1100 & t<1800, t>=e(end)-120}
    a1 = a;
    a1.status(a1.pair=="Mastoid" & missing{1}) = "weak";
    [s,issue] = verify_terminal_drift(a1,b,e,20,"Mastoid",w);
    verifyEqual(testCase,issue.identifier,'verify_terminal_drift:InsufficientEvidence')
    verifyTrue(testCase,all(s.source=="Mastoid"))
end
end

function [a,b,e,w] = sparse_boundaries()
[a,b,e,w] = fixture();
t = a.time_sec;
missing = (t>=780 & t<880) | (t>=2060 & t<=2220 & t~=2200);
a.status(a.pair=="Mastoid" & missing) = "weak";
end

function testFixedTerminalECGBiasAndRelativeWitness(testCase)
[a,b,e,w] = sparse_boundaries();
% ECG supplies the local clock. Mastoid is measured relative to ECG.
idx = a.pair=="Mastoid";
a.pair(idx) = "ECG";
a.pair(~idx) = "Mastoid";
b.pair = a.pair;
w.pair = "Mastoid";
for bias = [-.012 .016]
    adjusted = b;
    adjusted.delay_sec = b.delay_sec+bias;
    [~,issue] = verify_terminal_drift(a,adjusted,e,20,"ECG",w);
    verifyEqual(testCase,issue.identifier,'verify_terminal_drift:ResidualDelay')
    plan = verify_terminal_drift(a,adjusted,e,20,"ECG",w,[],bias);
    [report,issue,confirmed] = verify_terminal_drift(a,adjusted,e,20,"ECG",w,plan);
    verifyEmpty(testCase,issue)
    verifyEqual(testCase,report.source,plan.source)
    verifyTrue(testCase,any(report.source=="Mastoid"))
    verifyEqual(testCase,report.expected_bias_ms,1000*(bias+w.bias_sec*(report.source=="Mastoid")))
    verifyEqual(testCase,confirmed.raw_delay_sec,bias*ones(height(confirmed),1))
    verifyEqual(testCase,confirmed.delay_sec,zeros(height(confirmed),1))
    % Do not re-estimate the reference or witness bias at delivery.
    bad = adjusted;
    bad.delay_sec(idx) = bias+.020;
    [~,issue] = verify_terminal_drift(a,bad,e,20,"ECG",w,plan);
    verifyEqual(testCase,issue.identifier,'verify_terminal_drift:ResidualDelay')
    bad = adjusted;
    bad.delay_sec(~idx) = bad.delay_sec(~idx)+.020;
    [~,issue] = verify_terminal_drift(a,bad,e,20,"ECG",w,plan);
    verifyNotEmpty(testCase,issue)
end
end

function [a,b,e,w] = fixture()
e = [300 900 2100 3000];
w = struct('pair',"ECG",'bias_sec',.0078);
t = (0:20:e(end))';
time_sec = [t;t];
pair = repelem(["Mastoid";"ECG"],numel(t));
delay_sec = .8+max(0,time_sec-e(1))*.00015;
peak_r = .7*ones(size(time_sec));
status = repmat("accepted",size(time_sec));
a = table(time_sec,pair,delay_sec,peak_r,status);
b = a;
b.delay_sec = (pair=="ECG").*(w.bias_sec+.0035*min(1,max(0,(time_sec-e(2))/(e(3)-e(2)))));
end
