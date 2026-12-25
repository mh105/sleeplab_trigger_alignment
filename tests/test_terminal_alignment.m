function tests = test_terminal_alignment
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testNormalClocksAndTemporaryChangesStayOnOriginalPath(testCase)
[regular,~,~,stop] = signals(0);
t = regular.time_sec;
for d = [zeros(size(t)) .08*min(1,max(0,(t-6100)/330))]
    w = regular;
    w.delay_sec = .4+8e-6*t+d;
    verifyEmpty(testCase,detect_terminal_drift(w,[0 stop],1))
end
regular.pair(:) = "ECG";
verifyEmpty(testCase,detect_terminal_drift(regular,[0 stop],0))
verifyEmpty(testCase,detect_terminal_drift(regular,[13000 stop],1))
end

function testFirstCorrectionAlone(testCase)
[w,a,b,stop] = signals(0);
[p,issue] = refine_terminal_drift(detect_terminal_drift(w,[0 stop],1),a,b,1);
verifyEmpty(testCase,issue)
assertEqual(testCase,p.status,"accepted")
verifyEmpty(testCase,p.secondary)
verifyEqual(testCase,p.edges,[11600 stop],'AbsTol',2)
verifyEqual(testCase,p.zones(3),.00016*(stop-11600),'AbsTol',.001)
end

function testResidualFitAndRecordingClock(testCase)
[w,a,b,stop] = signals(.026);
[p,issue] = refine_terminal_drift(detect_terminal_drift(w,[0 stop],1),a,b,1);
verifyEmpty(testCase,issue)
assertEqual(testCase,p.status,"accepted")
verifyEqual(testCase,p.initial.status,"retry")
verifyEqual(testCase,p.first.status,"accepted")
verifyEqual(testCase,p.width_sec,20)
verifyEqual(testCase,p.secondary.status,"accepted")
verifyLessThanOrEqual(testCase,p.first.spread_sec,.005)
verifyEqual(testCase,p.zones(1:2,2),p.zones(2:3,1))
verifyEqual(testCase,p.zones(end,2),stop)
% Ordinary, accelerated, faster, and back to the first accelerated rate.
rates = p.zones(:,3)./(p.zones(:,2)-p.zones(:,1));
verifyEqual(testCase,rates(1),rates(3),'AbsTol',1e-10)
verifyGreaterThan(testCase,rates(2),rates(1))
p.segment = 1;
clock = struct('start_sec',0,'duration_sec',stop,'usable_sec',[0 stop]);
w.segment = ones(height(w),1);
w.local_sec = w.time_sec;
f = fit_recording_drift(w,clock,{},"continuous",p);
verifyEmpty(testCase,f.zone_probes)
verifyTrue(testCase,f.review_required,'A single measure still requires review.')
verifyLessThan(testCase,max(abs(w.delay_sec-physiology_delay(f,w.time_sec))),.015)
delivered = b;
delivered.delay_sec = b.delay_sec-physiology_delay(f,b.time_sec);
[~,issue] = verify_terminal_drift(p.before,delivered,p.edges,20,p.pair,[]);
verifyEmpty(testCase,issue)
verifyError(testCase,@()fit_recording_drift(w,clock,{},"leading",p), ...
    'fit_physiology_alignment:InvalidTerminalDrift')
end

function testCorroboratorMustResolveSameIncrement(testCase)
[w,a,b,stop] = signals(.026);
candidate = detect_terminal_drift(w,[0 stop],1);
other = b;
other.pair(:) = "ECG";
other.delay_sec = b.delay_sec+.007;
[p,issue] = refine_terminal_drift(candidate,a,[b;other],1);
verifyEmpty(testCase,issue)
assertEqual(testCase,numel(p.witnesses),1)
verifyEqual(testCase,p.witnesses.pair,"ECG")
verifyEqual(testCase,p.witnesses.bias_sec,.007,'AbsTol',.004)
offset = other;
offset.delay_sec = offset.delay_sec+.8;
[p,issue] = refine_terminal_drift(candidate,a,[b;offset],1);
verifyEmpty(testCase,issue)
verifyEmpty(testCase,p.witnesses)
flat = other;
flat.delay_sec = .4+8e-6*b.time_sec+160e-6*max(0,b.time_sec-11600);
[~,issue] = refine_terminal_drift(candidate,a,[b;flat],1);
verifyNotEmpty(testCase,issue)
% A reliable contradictory change cannot be treated as missing coverage.
other.delay_sec = other.delay_sec+.04*min(1,max(0,(b.time_sec-16100)/1000));
[~,issue] = refine_terminal_drift(candidate,a,[b;other],1);
assertNotEmpty(testCase,issue)
verifyEqual(testCase,issue.identifier,'fit_physiology_alignment:UnresolvedTerminalDrift')
[p,issue] = refine_terminal_drift(candidate,a,[b;other],0);
verifyEmpty(testCase,issue)
verifyEmpty(testCase,p.witnesses)
end

function [regular,short,long,stop] = signals(extra)
stop = 18000;
regular = windows(60,0,stop,extra);
c = detect_terminal_drift(regular,[0 stop],1);
short = windows(10,c.interval_sec(1),stop,extra);
long = windows(20,c.interval_sec(1),stop,extra);
end

function w = windows(width,start,stop,extra)
time_sec = (width/2:width:stop)';
time_sec = time_sec(time_sec>=start+width/2+3);
delay_sec = .4+8e-6*time_sec+160e-6*max(time_sec-11600,0) ...
    +extra*min(1,max(0,(time_sec-16100)/1000))+.0005*sin(time_sec);
n = numel(time_sec);
pair = repmat("Mastoid",n,1);
status = repmat("accepted",n,1);
peak_r = .6*ones(n,1);
w = table(time_sec,pair,delay_sec,peak_r,status);
end
