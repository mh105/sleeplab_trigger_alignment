function tests = test_measure_wide_lags
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testFullOverlapBothDirectionsOnTriggerClock(testCase)
for delay = [128.375 -179.75]
    args = fixture(delay);
    p = measure_wide_lags(args{:},[220 360]);
    verifyEqual(testCase,p.window,repelem([1;2],4))
    verifyEqual(testCase,p.pair,repmat(physiology_pairs().',2,1))
    verifyEqual(testCase,p.delay_sec,repmat(delay,8,1),'AbsTol',1/256)
    verifyGreaterThan(testCase,abs(p.peak_r),0.96)
    verifyEqual(testCase,sign(p.peak_r),repmat([-1;-1;1;1],2,1))
    verifyEqual(testCase,p.retained_fraction,ones(8,1))
end
end

function testMaskNativeRailsWithoutClosingHoles(testCase)
args = fixture(55.75);
% ECG is sampled at 512 Hz. Clip only samples that are skipped when
% downsampling. The support mask must remove neighboring samples too.
origin = (args{1}.edf_start_sample-1)/args{3}.trigger_Fs;
start = (origin+220-30)*512;
args{6}{4}(start+(2:2:12*512)) = args{5}(4).physical_max;
args{6}{5}(start/2+(1:31*256)) = args{5}(5).physical_min;
p = measure_wide_lags(args{:},220);
ecg = p(p.pair=="ECG",:);
verifyLessThan(testCase,ecg.retained_fraction,0.8)
verifyGreaterThan(testCase,ecg.retained_fraction,0.79)
verifyGreaterThan(testCase,ecg.peak_r,0.96)
verifyEqual(testCase,ecg.delay_sec,55.75,'AbsTol',1/256)
verifyTrue(testCase,isnan(p.delay_sec(p.pair=="Mastoid")))
verifyTrue(testCase,isnan(p.peak_r(p.pair=="Mastoid")))
end

function testKeepOriginalIndicesForMissingEvidence(testCase)
args = fixture(10);
args{3}.clinical_outages_sec = [350 355];
args{5}(2).physical_dimension = 'mV';
args{5}(4).signal_labels = 'E2'; % duplicate E2 and missing ECG
p = measure_wide_lags(args{:},[200 220 360]);
verifyEqual(testCase,p.window,repelem((1:3)',4))
verifyTrue(testCase,all(isnan(p.delay_sec) & isnan(p.peak_r)))
args = fixture(10);
args{3}.clinical_outages_sec = [350 355];
args{2}.EEG.data(4,:) = 0;
args{7} = {'M2','VEOGL'}; % invalid single-source comparison
p = measure_wide_lags(args{:},[200 220 360]);
verifyEqual(testCase,p.status(p.window==1 & p.pair=="EOG_bipolar"),"edge")
verifyEqual(testCase,p.status(p.window==3 & p.pair=="EOG_bipolar"),"outage")
verifyTrue(testCase,all(p.status(p.pair=="EOG_M2")=="unavailable"))
verifyEqual(testCase,p.pair(isfinite(p.delay_sec)),"EOG_bipolar")
verifyEqual(testCase,p.window(isfinite(p.delay_sec)),2)
end

function args = fixture(delay)
% Nonzero start indices, fitted intercept and drift, unequal EDF rates
% and polarity reversals. HD mastoids also supply the ECG surrogate.
duration = 590;
trigger_rate = 128;
hd_prefix = 171;
edf_prefix = 4*trigger_rate+17;
segment = table(hd_prefix+1,hd_prefix+1+duration*500, ...
    edf_prefix+1,edf_prefix+1+duration*trigger_rate,duration,0.17,200e-6, ...
    'VariableNames',{'eeg_start_sample','eeg_end_sample','edf_start_sample', ...
    'edf_end_sample','eeg_duration_sec','trigger_intercept_sec','trigger_drift_sec_per_sec'});
hd_t = 0.17+(1+200e-6)*((0:hd_prefix+duration*500)-hd_prefix)/500-delay;
edf_t = (0:(duration+8)*512-1)/512-edf_prefix/trigger_rate;
stream = RandStream('mt19937ar','Seed',93);
source = 12*randn(stream,(duration+400)*100,4);
time = (0:size(source,1)-1)/100-200;
edf = interp1(time,source,edf_t(1:2:end),'linear');
ecg = interp1(time,source(:,4),edf_t,'linear');
signals = {edf(:,1),edf(:,2),edf(:,3),ecg,edf(:,2)+edf(:,4)};
hd = interp1(time,source,hd_t,'linear').';
EEG.data = [8000-hd(1,:); 3000-hd(2,:); -hd(3,:); hd(4,:)+hd(2,:); hd(2,:)];
EEG.chanlocs = struct('labels',{'VEOGL','RD6','R1','Lm','Rm'});
[eeg_input,edf_input] = initialize_alignment_inputs(EEG,500, ...
    zeros(1,(duration+8)*trigger_rate),trigger_rate,256);
header.data_record_duration = 2;
headers = struct('signal_labels',{'E1','M2','E2','ECG II','M1'}, ...
    'physical_min',-1465,'physical_max',1465,'digital_min',-32768, ...
    'digital_max',32767,'samples_in_record',512,'physical_dimension','uV');
headers(4).samples_in_record = 1024;
args = {segment,eeg_input,edf_input,header,headers,signals,{}};
end
