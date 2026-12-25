function tests = test_measure_qrs_delays
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testSignedDriftAndPolarityOnNativeClocks(testCase)
for direction = [1 -1]
    args = fixture(direction);
    [beats,shapes] = measure_qrs_delays(args{:});
    good = beats(beats.status=="accepted",:);
    verifyGreaterThan(testCase,height(good),170)
    verifyEqual(testCase,shapes.time_sec,good.time_sec)
    verifySize(testCase,shapes.edf,[height(good) 131])
    verifySize(testCase,shapes.hd,[height(good) 131])
    verifyEqual(testCase,beats,measure_qrs_delays(args{:}))
    verifyEqual(testCase,sign(good.peak_r),repmat(direction,height(good),1))
    verifyEqual(testCase,good.delay_sec,lag_at(good.time_sec,direction),'AbsTol',0.0006)
    verifyTrue(testCase,all(good.time_sec>=23 & good.time_sec<=217))
    args{11} = -direction;
    [wrong,shapes] = measure_qrs_delays(args{:});
    verifyFalse(testCase,any(wrong.status=="accepted"))
    verifyEmpty(testCase,shapes.time_sec)
    args{11} = 0;
    [wrong,shapes] = measure_qrs_delays(args{:});
    verifyEmpty(testCase,wrong)
    verifyEmpty(testCase,shapes.time_sec)
end
end

function testProbeUsesPostRestartClockAndPreservesLocalRateChange(testCase)
args = fixture(-1);
original = measure_qrs_delays(args{:});
origin = (args{1}.edf_start_sample-1)/args{3}.trigger_Fs;
args{3}.wide_outage_sec = origin+[2 18];
args{3}.coarse_sec = 121;
args{1}.trigger_intercept_sec = args{1}.trigger_intercept_sec+121;
beats = measure_qrs_delays(args{:});
verifyEqual(testCase,beats.status,original.status)
verifyEqual(testCase,beats.delay_sec,original.delay_sec,'AbsTol',1e-9)
args{9} = [15 220];
verifyError(testCase,@()measure_qrs_delays(args{:}),'measure_qrs_delays:Outage')
end

function testDeliveredSamplesAndMaskedEdges(testCase)
args = fixture(-1);
fs = args{3}.Fs;
t = (0:240*fs)/fs;
delivered = struct('data',[zeros(size(t));-15*qrs(t-.004)], ...
    'labels',{{'C3','Lm-Rm'}},'valid_range',[1+2*fs numel(t)-fs]);
args(8:10) = {delivered,[0 240],0};
beats = measure_qrs_delays(args{:});
good = beats(beats.status=="accepted",:);
verifyGreaterThan(testCase,height(good),100)
verifyTrue(testCase,all(good.time_sec>=65 & good.time_sec<=176))
verifyEqual(testCase,good.delay_sec,repmat(.004,height(good),1),'AbsTol',.0006)
args{8}.labels{2} = 'missing';
verifyEmpty(testCase,measure_qrs_delays(args{:}))
end

function testLocalDamageIsExcludedFromTemplateAndTiming(testCase)
args = fixture(1);
origin = (args{1}.edf_start_sample-1)/args{3}.trigger_Fs;
args{6}{1}(round((origin+85)*512)+2) = args{5}.physical_max;
args{2}.EEG.data(1,args{1}.eeg_start_sample+135*500) = NaN;
beats = measure_qrs_delays(args{:});
good = beats(beats.status=="accepted",:);
verifyGreaterThan(testCase,height(good),150)
verifyTrue(testCase,all(abs(good.time_sec-85)>3))
verifyTrue(testCase,all(abs(good.time_sec+good.delay_sec-135)>3))
verifyEqual(testCase,good.delay_sec,lag_at(good.time_sec,1),'AbsTol',.0006)
end

function testNoUsableECG(testCase)
args = fixture(1);
args{9} = [40 45];
verifyEmpty(testCase,measure_qrs_delays(args{:}))
args{9} = [0 240];
args{2}.EEG.chanlocs(2).labels = 'Lm';
verifyEmpty(testCase,measure_qrs_delays(args{:}))
args{2}.EEG.chanlocs(2).labels = 'Rm';
args{6}{1}(:) = 0;
verifyEmpty(testCase,measure_qrs_delays(args{:}))
end

function args = fixture(direction)
% Unequal sampling rates, nonzero first indices and a fitted trigger clock.
duration = 240;
edf_prefix = 141;
hd_prefix = 932;
segment = table(edf_prefix+1,edf_prefix+1+duration*128,hd_prefix+1, ...
    hd_prefix+1+duration*500,duration,0.017,-27e-6,'VariableNames', ...
    {'edf_start_sample','edf_end_sample','eeg_start_sample','eeg_end_sample', ...
    'eeg_duration_sec','trigger_intercept_sec','trigger_drift_sec_per_sec'});
th = .017+(1-27e-6)*((0:duration*500+hd_prefix)-hd_prefix)/500;
te = (0:(duration+2)*512-1)/512-edf_prefix/128;
% Invert a known temporary change in rate to synthesize the HD signal.
knots = [-5 90 144 duration+5];
local = interp1(knots+lag_at(knots,direction),knots,th);
EEG.chanlocs = struct('labels',{'Lm','Rm'});
reference = 0.7*cos(th);
EEG.data = [reference+direction*15*qrs(local);reference];
eeg_input.EEG = EEG;
edf_input = struct('Fs',256,'trigger_Fs',128,'DC_trace',zeros(1,(duration+2)*128));
header.data_record_duration = 2;
meta = struct('signal_labels','ECG II','physical_dimension','uV','samples_in_record',1024, ...
    'physical_min',-5860,'physical_max',5860,'digital_min',-32768,'digital_max',32767);
args = {segment,eeg_input,edf_input,header,meta,{730*qrs(te)}, ...
    {},[],[20 220],direction*.4,direction};
end

function x = qrs(t)
d = mod(t+0.5,1)-0.5;
x = exp(-(d/.015).^2)-.25*exp(-((d+.026)/.012).^2)+.01*sin(2*pi*13.3*t);
end

function lag = lag_at(t,direction)
lag = direction*(.388+0.024*min(1,max(0,(t-90)/54)));
end
