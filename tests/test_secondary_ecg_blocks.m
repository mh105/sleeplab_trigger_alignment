function tests = test_secondary_ecg_blocks
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testWeakScalpWindowsPredictHeldOutPositions(testCase)
[w,c,p,m] = fixture(60);
% Two direct pairs per episode cannot establish a position effect.
% The weaker waveform comparisons have ten windows per episode.
p.episodes = ceil(w.time_sec/1200);
p.codes = 3+3*mod(p.episodes-1,2);
w.delay_sec(w.pair=="ECG" & p.codes==6) = w.delay_sec(w.pair=="ECG" & p.codes==6)-.005;
verifyError(testCase,@()fit_recording_drift(w,c,{},"continuous",[],p), ...
    'fit_physiology_alignment:ConflictingEstimates')
p.collect = @(~) m;
f = fit_recording_drift(w,c,{},"continuous",[],p);
q = f.secondary_ecg;
verifyEqual(testCase,q.method,"pooled position")
verifyEqual(testCase,nnz(isfinite(q.windows.difference_sec)),20)
verifyEqual(testCase,q.windows.train_count,40*ones(height(q.windows),1))
verifyEqual(testCase,q.windows.expected_sec,.015+.005*(q.windows.code==3),'AbsTol',1e-9)
verifyEqual(testCase,f.reference,"Mastoid")
verifyEqual(testCase,f.support,"Mastoid")
verifyEqual(testCase,f.partial_support,"ECG")
verifyEqual(testCase,physiology_delay(f,w.time_sec),.4+3e-6*w.time_sec,'AbsTol',1e-10)
% One consistent but contradictory weak block is absent from the direct
% pairs. Its 40 ms shift must veto a favorable median and overall p95.
m.sxy(1:10,:) = circshift(m.sxy(1:10,:),8,2);
p.collect = @(~) m;
verifyError(testCase,@()fit_recording_drift(w,c,{},"continuous",[],p), ...
    'fit_physiology_alignment:ConflictingEstimates')
end

function testPassingSparsePairsRemainIndependent(testCase)
[w,c,p,m] = fixture(6);
w.delay_sec(w.pair=="ECG") = w.delay_sec(w.pair=="ECG")-.012;
raw = fit_recording_drift(w,c,{},"continuous");
p.collect = @(~) m;
f = fit_recording_drift(w,c,{},"continuous",[],p);
verifyEqual(testCase,f.ecg_diagnostic.method,"pooled with fragments constant")
verifyEqual(testCase,rmfield(f,'ecg_diagnostic'),raw)
% Errors from the optional waveform read cannot reopen the clock search.
p.collect = @(~) error('fit_physiology_alignment:PoorPrediction','Missing optional samples.');
verifyWarning(testCase,@()fit_recording_drift(w,c,{},"continuous",[],p), ...
    'fit_recording_drift:ECGDiagnosticUnavailable')
end

function testShortFragmentsValidateOnlyAFrozenConstant(testCase)
[w,c,p,m] = fixture(6);
% A brief position has ECG but no direct or pooled Mastoid. It still
% owes the same ECG error and reproduction checks as the long stay.
rare = w.time_sec==30;
p.codes(rare) = 4;
p.episodes(rare) = 2;
p.collect = @(~) m;
f = fit_recording_drift(w,c,{},"continuous",[],p);
q = f.secondary_ecg;
verifyEqual(testCase,q.method,"pooled with fragments constant")
verifyEqual(testCase,q.blocks.fragments,10*ones(10,1))
verifyEqual(testCase,q.blocks.retained_sec,60*ones(10,1))
verifyEqual(testCase,q.windows.train_count,90*ones(height(q.windows),1))
verifyEqual(testCase,q.raw_p95_sec,.020,'AbsTol',1e-9)
verifyLessThan(testCase,q.scored_p95_sec,1e-9)
verifyEqual(testCase,f.pair_models_sec(f.pair_names=="ECG",:),[.420 .036],'AbsTol',1e-9)
verifyFalse(testCase,f.review_required)
after = w;
after.delay_sec = w.delay_sec-physiology_delay(f,w.time_sec);
[~,~,issue] = verify_physiology_alignment(w,after,f,c.duration_sec,[]);
verifyEmpty(testCase,issue)
bad = after;
bad.status(rare & w.pair=="ECG") = "weak";
[~,~,issue] = verify_physiology_alignment(w,bad,f,c.duration_sec,[]);
verifyEqual(testCase,issue.identifier,'verify_physiology_alignment:ECGPosition')
% An apparent disappearance of bias on delivery must fail the original
% prediction. Re-estimating it on the delivered signals would hide this.
after.delay_sec(after.pair=="ECG") = 0;
[~,~,issue] = verify_physiology_alignment(w,after,f,c.duration_sec,[]);
verifyEqual(testCase,issue.identifier,'verify_physiology_alignment:ECGPosition')
end

function testFragmentsCannotBridgeMissingDataOrContradictoryEvidence(testCase)
[w,c,p,m] = fixture(5);
id = 'fit_physiology_alignment:ConflictingEstimates';
% Fifty seconds per tenth remains insufficient even across a long stay.
p.collect = @(~) m;
verifyError(testCase,@()fit_recording_drift(w,c,{},"continuous",[],p),id)
[w,c,p,m] = fixture(6);
bad = m;
bad.sxy(1:10,:) = -bad.sxy(1:10,:);
p.collect = @(~) bad;
verifyError(testCase,@()fit_recording_drift(w,c,{},"continuous",[],p),id)
% The blocks can agree with each other but have the wrong polarity
% for the very same scalp comparison used to establish the clock.
bad.sxy = -m.sxy;
p.collect = @(~) bad;
verifyError(testCase,@()fit_recording_drift(w,c,{},"continuous",[],p),id)
% Pooling evidence in the first segment cannot validate the second.
c.start_sec = [0;6000];
late = w.time_sec>6000;
w.segment(late) = 2;
w.local_sec(late) = w.time_sec(late)-6000;
p.episodes(late) = 2;
p.collect = @(~) m(m.time_sec<6000,:);
verifyError(testCase,@()fit_recording_drift(w,c,{},"continuous",[],p),id)
end

function [w,c,p,m] = fixture(seconds)
fs = 200;
c = struct('start_sec',0,'duration_sec',12000,'usable_sec',[0 12000]);
time_sec = repelem((30:60:12000)',2);
segment = ones(size(time_sec));
pair = repmat(["Mastoid";"ECG"],200,1);
status = repmat("accepted",size(time_sec));
slot = ceil(mod(time_sec,1200)/60);
status((pair=="Mastoid" & slot<13) | (pair=="ECG" & slot>14)) = "weak";
pool = pair=="Mastoid" & slot>=2 & slot<=11;
if seconds<30, status(pool) = "bad signal"; end
peak_r = .7*segment;
peak_r(pool) = .08;
delay_sec = .4+3e-6*time_sec+.020*(pair=="ECG");
delay_sec(status~="accepted") = NaN;
w = table(time_sec,segment,pair,status,peak_r,delay_sec);
w.local_sec = time_sec;
p = struct('codes',3*segment,'episodes',segment,'widths',60,'fs',fs);
% Simulate moments from rejected mastoid windows only, all with concurrent
% accepted ECG. The scalp peak is centered on the frozen scalp clock.
m = w(pool,{'segment','time_sec','pair'});
lags = -2*fs:2*fs;
samples = fs*seconds*ones(height(m),1);
m.n = samples*(seconds>=30);
m.fragment_n = samples*(seconds<30);
m.sx = zeros(height(m),numel(lags));
m.sxx = repmat(samples,1,numel(lags));
m.sxy = .08*samples.*exp(-.5*(lags/2).^2);
m.sy = zeros(height(m),1);
m.syy = samples;
end
