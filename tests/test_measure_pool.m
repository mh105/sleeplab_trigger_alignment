function tests = test_measure_pool
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testPositionFragmentsDoNotEnterOrdinaryOrExtendedEvidence(testCase)
[args,pool] = fixture();
fs = args{3}.Fs;
pool.pairs = "Mastoid";
% Sparse rails plus 125 ms FIR guards leave exactly three usable seconds
% at 120 s and one sample fewer at 240 s.
for center = [120 240]
    first = (center-30)*fs+1;
    last = (center+27)*fs-fs/8+(center==240);
    args{6}{1}([first last:-50:first]) = 1465;
end
raw = measure_physiology_lags(args{:});
check = raw.pair=="Mastoid" & ismember(raw.time_sec,[120 240]);
verifyEqual(testCase,raw.status(check),["bad signal";"bad signal"])
verifyEqual(testCase,raw.retained_fraction(check),[3*fs;3*fs-1]/(60*fs))
[~,~,ordinary] = measure_physiology_lags(args{:},[],[0 420],[],pool);
pool.extended = true;
[~,~,extended] = measure_physiology_lags(args{:},[],[0 420],[],pool);
verifyEqual(testCase,extended,ordinary)
pool.extended = false;
pool.position_fragments = true;
[w,~,s] = measure_physiology_lags(args{:},[],[0 420],[],pool);
verifyEqual(testCase,s.n,ordinary.n)
verifyEqual(testCase,s.fragment_n,[0;3*fs;0;0;0;0])
verifyEqual(testCase,w.status(2),"fragment")
verifyTrue(testCase,all(isnan(w.delay_sec)))
verifyGreaterThan(testCase,max(abs(s.sxy(2,:))),0)
verifyEqual(testCase,s.sxy(4,:),ordinary.sxy(4,:))
% Voltage checks still apply to the retained samples.
args{6}{1}(149*fs+(1:fs)) = args{6}{1}(149*fs+(1:fs))+1200;
[~,~,invalid] = measure_physiology_lags(args{:},[],[0 420],[],pool);
verifyEqual(testCase,nnz(invalid.fragment_n),0)
end

function testPositionFragmentsRequireOriginalScalpGrid(testCase)
[args,pool,delivered] = fixture();
pool.position_fragments = true;
id = 'measure_physiology_lags:InvalidFragmentPass';
verifyError(testCase,@()measure_physiology_lags(args{:},[],[0 420],[],pool),id)
pool.pairs = "Mastoid";
verifyError(testCase,@()measure_physiology_lags(args{:},delivered,[0 420],[],pool),id)
verifyError(testCase,@()measure_physiology_lags(args{:},[],[0 420],10,pool),id)
pool.extended = true;
verifyError(testCase,@()measure_physiology_lags(args{:},[],[0 420],[],pool),id)
end

function testShortFragmentsOnlyForExtendedPooling(testCase)
[args,pool] = fixture();
fs = args{3}.Fs;
% Retain approximately 20 seconds of the window centered at 120 s.
% Sparse rails and their filter guards mask this interval without
% triggering the separate rejection for a sustained flat electrode.
args{6}{1}(90*fs+1:50:130*fs) = 1465;
args{6}{1}(150*fs+1:50:210*fs) = 1465;
pool.pairs = "Mastoid";
ordinary = measure_physiology_lags(args{:});
verifyEqual(testCase,ordinary.status(ordinary.time_sec==120 & ordinary.pair=="Mastoid"),"bad signal")
[~,~,s] = measure_physiology_lags(args{:},[],[0 420],[],pool);
verifyEqual(testCase,s.n(2:3),[0;0])
pool.extended = true;
[~,~,s] = measure_physiology_lags(args{:},[],[0 420],[],pool);
verifyGreaterThan(testCase,s.n(2),15*fs)
verifyLessThan(testCase,s.n(2),20*fs)
verifyEqual(testCase,s.n(3),0)
end

function testSumsPreserveLagSignAndMaskClippedNativeSamples(testCase)
[args,pool] = fixture();
args{2}.EEG.data = circshift(args{2}.EEG.data,9,2);
args{6}{1}(120*256+1) = 1465; % M1 recovers with a 125 ms guard each side.
args{6}{3}(120*256+1) = 1465; % No clipped ECG recovery.
[w,~,s] = measure_physiology_lags(args{:},[],[0 420],[],pool);
verifyEqual(testCase,s.time_sec,repelem((60:60:360)',2))
verifyEqual(testCase,s.pair,repmat(["Mastoid";"ECG"],6,1))
verifySize(testCase,s.sxy,[12 2*round(physiology_search_seconds()*256)+1])
verifyEqual(testCase,s.n(3:4),[60*256-65;0])
verifyTrue(testCase,w.masked(3))
verifyEqual(testCase,w.status(4),"bad signal")
verifyEqual(testCase,nnz(s.sxy(s.n==0,:)),0)
for pair = pool.pairs
    r = pearson(s(s.pair==pair,:));
    [peak,i] = max(r);
    verifyGreaterThan(testCase,peak,0.999)
    verifyEqual(testCase,i-(numel(r)+1)/2,9)
end
end

function testFrozenClockIncludesLocalRampAndWideRestartOnce(testCase)
[args,pool,delivered] = fixture();
pool.pairs = "Mastoid";
pool.timing.offset_sec = 0.33;
pool.timing.drift_sec_per_sec = 50e-6;
pool.timing.zones = [110 140 0.12];
pool.timing.restarts = table(178,185,178,185,3.2,'VariableNames', ...
    {'flat_start_sec','flat_end_sec','gap_start_sec','gap_end_sec','shift_sec'});
args{3}.wide_outage_sec = [178 185];
args{3}.coarse_sec = 3.2;
% Synthesize the raw HD signal on its original clock. No separate outage
% metadata is needed to reject any window touching the mapped restart.
t = (0:420*256)/256;
edf = [0 110 140 178 185 420];
hd = 0.33 + 1.00005*edf + [0 0 0.12 0.12 3.32 3.32];
source = interp1(hd,edf,t,'linear','extrap');
args{2}.EEG.data = interp1(t,args{2}.EEG.data.',source,'linear','extrap').';
[~,~,s] = measure_physiology_lags(args{:},[],[0 420],[],pool);
verifyEqual(testCase,s.time_sec(s.n>0),[120;240;300])
for row = find(s.n>0)'
    r = pearson(s(row,:));
    verifyGreaterThan(testCase,r((numel(r)+1)/2),0.99)
end
args{3}.clinical_outages_sec = [178 185];
[~,~,d] = measure_physiology_lags(args{:},delivered,[0 420],[],pool);
verifyEqual(testCase,d.time_sec(d.n>0),s.time_sec(s.n>0))
r = pearson(d);
verifyGreaterThan(testCase,r((numel(r)+1)/2),0.999)
end

function testPrepassRequiresSupportedDeliveryMargins(testCase)
[args,pool,delivered] = fixture();
pool.pairs = "Mastoid";
args{3}.wide_outage_sec = [-5 30];
pool.timing.offset_sec = 30;
delivered.valid_range = delivered.valid_range + [30 -30]*256;
[~,~,s] = measure_physiology_lags(args{:},[],[0 420],[],pool);
[~,~,d] = measure_physiology_lags(args{:},delivered,[0 420],[],pool);
verifyEqual(testCase,s.time_sec(s.n>0),[180;240])
verifyEqual(testCase,d.n,s.n)
end

function testWeakMastoidConfirmsButDoesNotChangeECGClock(testCase)
duration = 1860;
[args,pool,delivered] = fixture(duration);
fs = args{3}.Fs;
% ECG is clear. Add independent noise to the matched clinical difference
% so its r is far below the ordinary 0.20 threshold in individual minutes.
stream = RandStream('mt19937ar','Seed',12);
signals = args{6};
signals{1} = signals{2} + .08*signals{3} + randn(stream,size(signals{3}));
args{6} = signals;
args{2}.EEG.data = circshift(args{2}.EEG.data,fs/2,2);
ordinary = measure_physiology_lags(args{:});
fit = fit_physiology_alignment(ordinary,duration,[]);
assertTrue(testCase,fit.review_required)
assertEqual(testCase,fit.reference,"ECG")
verifyEqual(testCase,fit.offset_sec,.5,'AbsTol',.001)
verifyEqual(testCase,nnz(ordinary.status=="accepted" & ordinary.pair=="Mastoid"),0)
pool.pairs = pooled_physiology_pairs(fit);
pool.timing = fit;
limits = [0 duration];
[~,~,s] = measure_physiology_lags(args{:},[],limits,[],pool);
s.segment = ones(height(s),1);
[prior,issue] = pool_physiology_evidence(s,fit,fs);
assertEmpty(testCase,issue)
verifyEqual(testCase,prior.support,"Mastoid")
verifyLessThan(testCase,max(abs(prior.blocks.peak_r(prior.blocks.selected))),.20)
[~,~,d] = measure_physiology_lags(args{:},delivered,limits,[],pool);
d.segment = ones(height(d),1);
[verified,issue] = pool_physiology_evidence(d,fit,fs,prior);
verifyEmpty(testCase,issue)
verifyEqual(testCase,verified.support,"Mastoid")
verifyEqual(testCase,fit.support,"ECG")
end

function testPooledMastoidCorrectsOnlyECGInterceptAndReproducesAtDelivery(testCase)
duration = 4260;
[args,pool,delivered] = fixture(duration);
fs = args{3}.Fs;
limits = [0 duration];
% The clinical mastoid difference lags clinical ECG by two samples.
% Advancing HD by the entire ECG delay would overshoot the scalp signal.
stream = RandStream('mt19937ar','Seed',12);
ecg = args{6}{3};
args{6}{1} = args{6}{2} + .135*circshift(ecg,2,2) + randn(stream,size(ecg));
args{2}.EEG.data = circshift(args{2}.EEG.data,fs/2,2);
ordinary = measure_physiology_lags(args{:});
ordinary.segment = ones(height(ordinary),1);
fit = fit_physiology_alignment(ordinary,duration,[]);
assertEqual(testCase,fit.reference,"ECG")
assertTrue(testCase,fit.review_required)
pool.pairs = pooled_physiology_pairs(fit);
pool.timing = fit;
[~,~,s] = measure_physiology_lags(args{:},[],limits,[],pool);
s.segment = ones(height(s),1);
[prior,issue] = pool_physiology_evidence(s,fit,fs);
assertEmpty(testCase,issue)
assertEqual(testCase,prior.support,"Mastoid")
blocks = prior.blocks(prior.blocks.selected,:);
assertGreaterThanOrEqual(testCase,height(blocks),10)
verifyEqual(testCase,median(blocks.delay_ms),-2000/fs,'AbsTol',1)
fit.pool = prior;
fit.review_required = false;
fit = calibrate_ecg_offset(fit,ordinary);
verifyEqual(testCase,fit.offset_sec,.5-2/fs,'AbsTol',.001)
verifyEqual(testCase,fit.drift_sec_per_sec,pool.timing.drift_sec_per_sec)

% Both rates are 256 Hz in this fixture. Sample the native difference on
% the calibrated clock, then independently remeasure both comparisons.
hd = args{2}.EEG.data(1,:)-args{2}.EEG.data(2,:);
t = (0:numel(hd)-1)/fs;
source = t+physiology_delay(fit,t);
delivered.data = interp1(t,hd,source,'linear',0);
delivered.valid_range = [find(source>=0,1) find(source<=duration,1,'last')];
[~,~,d] = measure_physiology_lags(args{:},delivered,limits,[],pool);
d.segment = ones(height(d),1);
[verified,issue] = pool_physiology_evidence(d,fit,fs,prior);
verifyEmpty(testCase,issue)
assertEqual(testCase,verified.support,"Mastoid")
verifyLessThan(testCase,median(abs(verified.blocks.delay_ms(verified.blocks.selected))),1.5)
after = measure_physiology_lags(args{:},delivered,limits);
after.segment = ones(height(after),1);
[delivery,~,issue] = verify_physiology_alignment(ordinary,after,fit,duration,[]);
verifyEmpty(testCase,issue)
verifyEqual(testCase,delivery.median_sec,2/fs,'AbsTol',.001)
end

function testRefitRemeasuresScalpResidualsAcrossChangingDrift(testCase)
% Require enough windows on both ends for multiple disjoint blocks.
duration = 4260;
[args,pool] = fixture(duration);
fs = args{3}.Fs;
pool.pairs = "Mastoid";
pool.timing.offset_sec = -.013;
pool.timing.drift_sec_per_sec = 6e-6;
limits = [0 duration];
[~,~,before] = measure_physiology_lags(args{:},[],limits,[],pool);
pool.timing.offset_sec = 0;
pool.timing.drift_sec_per_sec = 0;
[~,~,after] = measure_physiology_lags(args{:},[],limits,[],pool);
before.segment = ones(height(before),1);
after.segment = before.segment;
fit = struct('reference',"ECG",'usable_sec',limits,'pair_names',physiology_pairs());
fit.pair_status = repmat("insufficient coverage",4,1);
[result,issue] = pool_physiology_evidence(after,fit,fs);
assertEmpty(testCase,issue)
result.extended = false;
r = compare_ecg_refit_pool(before,result,fs);
chosen = r(r.selected,:);
assertGreaterThanOrEqual(testCase,height(chosen),2)
verifyTrue(testCase,all(chosen.comparison=="paired"))
verifyGreaterThan(testCase,chosen.before_ms(1),5)
verifyLessThan(testCase,chosen.before_ms(end),-2)
verifyLessThan(testCase,max(abs(chosen.after_ms)),.1)
end

function r = pearson(s)
n = sum(s.n);
x = sum(s.sx,1);
y = sum(s.sy);
r = (sum(s.sxy,1)-x*y/n)./sqrt((sum(s.sxx,1)-x.^2/n)*(sum(s.syy)-y^2/n));
end

function [args,pool,delivered] = fixture(duration)
if nargin==0, duration = 420; end
fs = 256;
count = duration*fs+1;
segment = table(1,count,1,duration*128+1,'VariableNames', ...
    {'eeg_start_sample','eeg_end_sample','edf_start_sample','edf_end_sample'});
stream = RandStream('mt19937ar','Seed',4);
common = randn(stream,1,count);
shared = randn(stream,1,count);
EEG.data = [common+shared; common];
EEG.chanlocs = struct('labels',{'Lm','Rm'});
[eeg_input,edf_input] = initialize_alignment_inputs(EEG,fs,zeros(1,duration*128),128,fs);
header.data_record_duration = 1;
headers = struct('signal_labels',{'M1','M2','ECG II'}, ...
    'physical_min',-1465,'physical_max',1465,'digital_min',-32768, ...
    'digital_max',32767,'samples_in_record',fs,'physical_dimension','uV');
signals = {EEG.data(1,1:end-1),EEG.data(2,1:end-1),shared(1:end-1)};
args = {segment,eeg_input,edf_input,header,headers,signals,{}};
pool.pairs = ["Mastoid","ECG"];
pool.timing = struct('offset_sec',0,'drift_sec_per_sec',0);
delivered.labels = {'Lm-Rm'};
delivered.data = shared;
delivered.valid_range = [1 count];
end
