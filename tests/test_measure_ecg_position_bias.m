function tests = test_measure_ecg_position_bias
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testCalibrateFromRepeatedPositionWithShortSecondEpisode(testCase)
[w,m,c,e,fs,fit] = fixture();
% Same position, separated episodes with a common 20 ms ECG bias.
c(:) = 3;
w.delay_sec(9:end) = w.delay_sec(9:end)+.025;
m = fragment_counts(m,fs,[60*ones(8,1);repmat([3;12],4,1)]);
ordinary = measure_ecg_position_bias(w,removevars(m,'fragment_n'),c,e,fs,fit);
verifyEqual(testCase,ordinary.episodes,1)
[s,b] = measure_ecg_position_bias(w,m,c,e,fs,fit);
verifyEqual(testCase,s.episodes,2)
verifyEqual(testCase,b.fragments,[0;8])
verifyEqual(testCase,b.retained_sec,[480;60])
verifyEqual(testCase,b.status,["confirmed";"confirmed"])
verifyEqual(testCase,b.bias_sec,[.020;.020],'AbsTol',1e-8)
verifyEqual(testCase,m.n(9:end),zeros(8,1))
% Short samples cannot cross recording tenths, or use an unconfirmed ECG.
fit.usable_sec = [0 7200];
[s,b] = measure_ecg_position_bias(w,m,c,e,fs,fit);
verifyEqual(testCase,s.episodes,1)
verifyEqual(testCase,b.status,["confirmed";"sparse";"sparse"])
fit.usable_sec = [0 12000];
w.status(10) = "weak";
[s,b] = measure_ecg_position_bias(w,m,c,e,fs,fit);
verifyEqual(testCase,s.episodes,1)
verifyEqual(testCase,b.fragments,[0;7])
verifyEqual(testCase,b.status(2),"sparse")
end

function testFragmentsRequireBothHalvesAndReproduciblePeaks(testCase)
[w,m,c,e,fs,fit] = fixture();
% First episode exceeds 60 seconds but has only 12 in the first half.
% Second episode has enough samples, but the two halves disagree.
m = fragment_counts(m,fs,[3*ones(4,1);15*ones(12,1)]);
m.sxy(9:12,:) = -m.sxy(9:12,:);
[s,b] = measure_ecg_position_bias(w,m,c,e,fs,fit);
verifyEmpty(testCase,s)
verifyEqual(testCase,b.status,["sparse";"unresolved"])
end

function m = fragment_counts(m,fs,seconds)
for name = ["sxy","sxx","syy"]
    m.(name) = m.(name).*(seconds/60);
end
m.fragment_n = fs*seconds.*(seconds<30);
m.n = fs*seconds.*(seconds>=30);
end

function testSignedDifferencesCancelTheClockAndCommonRamp(testCase)
[w,m,c,e,fs,fit] = fixture();
% A changing common residual is included in all raw lags. The two
% episodes have true ECG minus scalp differences of +20 and -5 ms.
[s,b] = measure_ecg_position_bias(w,m,c,e,fs,fit);
verifyEqual(testCase,s.code,[3;6])
verifyEqual(testCase,s.bias_sec,[.020;-.005],'AbsTol',1e-8)
verifyEqual(testCase,b.status,["confirmed";"confirmed"])
verifyEqual(testCase,b.early_sec,s.bias_sec,'AbsTol',1e-8)
verifyEqual(testCase,b.late_sec,s.bias_sec,'AbsTol',1e-8)
verifyEqual(testCase,s.polarity,[-1;-1])
% Repeat on a zero clock, as for already resampled data. Neither the
% fitted intercept nor the ramp enters the physiological discrepancy.
w.delay_sec = w.delay_sec-physiology_delay(fit,w.time_sec);
zero = struct('offset_sec',0,'drift_sec_per_sec',0,'usable_sec',fit.usable_sec);
again = measure_ecg_position_bias(w,m,c,e,fs,zero);
verifyEqual(testCase,again.bias_sec,s.bias_sec,'AbsTol',1e-8)
end

function testConcurrentUsableWindowsAndMultipleScalpMeasures(testCase)
[w,m,c,e,fs,fit] = fixture();
eye = m;
eye.pair(:) = "EOG_M2";
eye.sxy = -eye.sxy;
w.status(1) = "ambiguous";
m.n(2) = 0;
c(3) = NaN;
e(3) = NaN;
% Shuffle the moments to ensure the join uses segment and time.
[s,b] = measure_ecg_position_bias(w,[m(end:-1:1,:);eye],c,e,fs,fit);
verifyEqual(testCase,height(s),4)
verifyTrue(testCase,all(b.status=="confirmed"))
verifyEqual(testCase,s.windows(s.code==3 & s.pair=="Mastoid"),5)
verifyEqual(testCase,s.windows(s.code==3 & s.pair=="EOG_M2"),6)
verifyEqual(testCase,s.bias_sec(s.code==3),[.020;.020],'AbsTol',1e-8)
verifyEqual(testCase,s.polarity(s.pair=="EOG_M2"),[1;1])
end

function testNoMixingAcrossErasBinsOrEpisodes(testCase)
[w,m,c,e,fs,fit] = fixture();
c(:) = 3;
fit.usable_sec = [0 7200];
fit.restarts = table(240,.003,'VariableNames',{'gap_end_sec','shift_sec'});
w.delay_sec(5:end) = w.delay_sec(5:end)+.003;
[s,b] = measure_ecg_position_bias(w,m,c,e,fs,fit);
verifyEqual(testCase,b.windows,4*ones(4,1))
verifyEqual(testCase,b.era,[1;2;2;2])
verifyEqual(testCase,b.bin,[1;1;1;2])
verifyEqual(testCase,s.episodes,[1;2])
verifyEqual(testCase,s.bins,[1;2])
verifyEqual(testCase,s.blocks,[1;3])
verifyEqual(testCase,b.bias_sec,[.020;.020;-.005;-.005],'AbsTol',1e-8)
end

function testIndependentHalvesAndPolarity(testCase)
[w,m,c,e,fs,fit] = fixture();
% A delay discrepancy or polarity reversal in one half invalidates a block.
bad = m;
bad.sxy(1:4,:) = circshift(bad.sxy(1:4,:),4,2);
bad.sxy(9:12,:) = -bad.sxy(9:12,:);
[s,b] = measure_ecg_position_bias(w,bad,c,e,fs,fit);
verifyEmpty(testCase,s)
verifyEqual(testCase,b.status,["unresolved";"unresolved"])
% Reversing a complete episode is also a conflict, even if the two
% independent half-blocks agree within each episode.
m.sxy(9:end,:) = -m.sxy(9:end,:);
[s,b] = measure_ecg_position_bias(w,m,c,e,fs,fit);
verifyEmpty(testCase,s)
verifyEqual(testCase,b.status,["conflict";"conflict"])
end

function testFractionalRecenteringAndSampleWeight(testCase)
[w,m,c,e,fs,fit] = fixture();
w.delay_sec = w.delay_sec+.5/fs;
% A half-sample displacement must survive interpolation without rounding.
% Cut each second window's sample count and energy by half.
odd = 2:2:height(m);
for name = ["sxy","sxx","syy","n"]
    m.(name)(odd,:) = m.(name)(odd,:)/2;
end
[s,b] = measure_ecg_position_bias(w,m,c,e,fs,fit);
verifyEqual(testCase,s.bias_sec,[.0225;-.0025],'AbsTol',1e-8)
verifyEqual(testCase,b.retained_sec,[360;360])
end

function testAmbiguousAndSparseEvidence(testCase)
[w,m,c,e,fs,fit] = fixture();
m.sxy = m.sxy+.6*circshift(m.sxy,fs,2);
m.n(9:13) = 0;
[s,b] = measure_ecg_position_bias(w,m,c,e,fs,fit);
verifyEmpty(testCase,s)
verifyEqual(testCase,b.status,["unresolved";"sparse"])
verifyEqual(testCase,b.windows,[8;3])
w.status(:) = "weak";
[s,b] = measure_ecg_position_bias(w,m,c,e,fs,fit);
verifyEmpty(testCase,s)
verifyEmpty(testCase,b)
end

function [w,m,c,e,fs,fit] = fixture()
fs = 200;
time_sec = (30:60:930)';
segment = ones(size(time_sec));
fit = struct('offset_sec',.3,'drift_sec_per_sec',2e-6,'usable_sec',[0 12000], ...
    'zones',[120 480 .008]);
c = repelem([3;6],8);
e = repelem([1;2],8);
common = repmat((-4:3)',2,1)/fs;
bias = repelem([.020;-.005],8);
delay = physiology_delay(fit,time_sec)+common+bias;
w = table(segment,time_sec,repmat("ECG",16,1),repmat("accepted",16,1),delay, ...
    'VariableNames',{'segment','time_sec','pair','status','delay_sec'});
pair = repmat("Mastoid",16,1);
lags = -fs*2:fs*2;
n = 60*fs*segment;
sx = zeros(16,numel(lags));
sxx = repmat(n,1,numel(lags));
sy = zeros(16,1);
syy = n;
sxy = -.08*n.*exp(-.5*((lags-common*fs)/2).^2);
m = table(segment,time_sec,pair,n,sx,sxx,sxy,sy,syy);
end
