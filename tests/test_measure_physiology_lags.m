function tests = test_measure_physiology_lags
tests = functiontests(localfunctions);
end

function setupOnce(~)
project_path = fileparts(fileparts(mfilename('fullpath')));
if isfolder(fullfile(project_path, 'helper_functions'))
    addpath(fullfile(project_path, 'helper_functions'))
end
end

function testTooShortToMeasureProvidesNoStandaloneFit(testCase)
args = make_fixture(64, 45, 0, 0);
[w, quality] = measure_physiology_lags(args{:});
verifyEmpty(testCase, w)
verifySize(testCase, quality, [0 5])
verifyError(testCase,@()fit_physiology_alignment(w,45,3), ...
    'fit_physiology_alignment:InsufficientCoverage')
end

function testWindowSizeUsesFullMatchedDuration(testCase)
% The old 15-minute cutoff no longer affects eligibility.
duration = [848.33594; 900-1/128; 900; 1093.734375; 1465.72656; 1506-1/128; 1506; 7200];
segments = table(duration,repmat("continuous",size(duration)), ...
    'VariableNames',{'edf_duration_sec','trigger_mode'});
seconds = physiology_window_seconds(segments);
verifyEqual(testCase,seconds,[30;30;30;30;30;30;60;60])
segments.trigger_mode(:) = "leading";
verifyEqual(testCase,physiology_window_seconds(segments),seconds)
end

function testShortSegmentsContributeMeasurements(testCase)
args = make_fixture(128,900,0.45,12e-6);
args{1}.edf_duration_sec = 900;
args{1}.trigger_mode = "continuous";
w = measure_physiology_lags(args{:},[],[0 900]);
verifyEqual(testCase,w.time_sec,repelem((30:30:870)',4))
fit = fit_physiology_alignment(w,900,1);
verifyEqual(testCase,fit.offset_sec,0.45,'AbsTol',0.001)
verifyEqual(testCase,fit.drift_sec_per_sec,12e-6,'AbsTol',1e-6)
% A shorter usable range restricts measurements, preserving the window centers.
partial = measure_physiology_lags(args{:},[],[12 600]);
verifyEqual(testCase,partial,w(w.time_sec<=582,:))
verifyError(testCase,@()fit_physiology_alignment(partial,900,1,[12 600]), ...
    'fit_physiology_alignment:InsufficientCoverage')
end

function testShortContinuousSegmentUsesRecordingChecks(testCase)
args = make_fixture(128,1094,0.7,8e-6);
seg = args{1};
seg.trigger_mode = "continuous";
seg.segment_index = 3;
seg.edf_duration_sec = 1094;
args{1} = seg;
args{2}.amplifier_interruptions = table();
w = measure_physiology_lags(args{:});
verifyEqual(testCase,height(w),4*36)
fit = fit_physiology_alignment(w,1094,3);
w.delay_sec(w.time_sec>547) = w.delay_sec(w.time_sec>547) + 0.620;
[checks,failure] = detect_physiology_interruptions(w,seg,args{2},[0 1094],fit);
verifyEmpty(testCase,checks)
verifyEmpty(testCase,failure)
args{6}{1}(:) = 0;
args{6}{4}(:) = 0;
bad = measure_physiology_lags(args{:});
verifyError(testCase,@()fit_physiology_alignment(bad,1094,3), ...
    'fit_physiology_alignment:InsufficientCoverage')
end

function testSignedSubsampleDelayAndPolarity(testCase)
for config = [64, 0.5667; 128, -0.2833; 64, -2.23; 128, 2.34].'
    args = with_mastoid(make_fixture(config(1), 126, config(2), 0));
    w = measure_physiology_lags(args{:});
    verifyEqual(testCase, w.time_sec, repelem([33; 93], 4))
    verifyEqual(testCase, w.pair, repmat(["EOG_M2"; "EOG_bipolar"; "ECG"; "Mastoid"], 2, 1))
    verifyEqual(testCase, w.status, repmat("accepted", 8, 1))
    verifyEqual(testCase, sign(w.peak_r), repmat([-1; -1; 1; 1], 2, 1))
    verifyEqual(testCase, w.delay_sec, repmat(config(2), 8, 1), 'AbsTol', 0.001)
    verifyFalse(testCase,any(w.masked))
    verifyEqual(testCase,w.retained_fraction,ones(8,1))
end
end

function testWideAdvanceStartsAtRecoveryOnly(testCase)
for coarse = [-6 6]
    % Leave enough HD support for both signs at the outer padded windows.
    args = with_mastoid(make_fixture(128,446,.45,0,.025,12e-6));
    shifted = with_mastoid(make_fixture(128,446,coarse+.45,0,.025,12e-6));
    args{2}.EEG.data(:,100001:end) = shifted{2}.EEG.data(:,100001:end);
    origin = (args{1}.edf_start_sample-1)/args{3}.trigger_Fs;
    args{3}.wide_outage_sec = origin+[155 250];
    args{3}.clinical_outages_sec = args{3}.wide_outage_sec;
    args{3}.coarse_sec = coarse;
    w = measure_physiology_lags(args{:});
    verifyTrue(testCase,any(w.time_sec<155) && any(w.time_sec>=250))
    verifyEqual(testCase,w.coarse_sec,coarse*(w.time_sec>=250))
    verifyTrue(testCase,all(w.status=="accepted"))
    verifyEqual(testCase,w.delay_sec,.45*ones(height(w),1),'AbsTol',.001)
end
end

function testRejectPeaksAtSearchBoundary(testCase)
for shift = [-2.5 2.5]
    args = with_mastoid(make_fixture(128,66,shift,0));
    w = measure_physiology_lags(args{:});
    verifyEqual(testCase,w.status,repmat("search limit",4,1))
end
end

function testDriftOverThirtyMinutes(testCase)
% Relative drift beyond the trigger-derived sample rate.
args = with_mastoid(make_fixture(128, 1806, -0.22, 18e-6));
w = measure_physiology_lags(args{:});
verifyEqual(testCase, height(w), 120)
verifyTrue(testCase, all(w.status == "accepted"))
verifyEqual(testCase, w.delay_sec, -0.22 + 18e-6*w.time_sec, 'AbsTol', 0.001)
fit = fit_physiology_alignment(w,1806,1);
verifyEqual(testCase,fit.offset_sec,-0.22,'AbsTol',0.001)
verifyEqual(testCase,fit.drift_sec_per_sec,18e-6,'AbsTol',1e-6)
end

function testInterruptedWaveformsOnAnExtrapolatedClock(testCase)
% Remove real samples from one stream at a time, keeping the provisional
% mapping fixed. The trailing fill lies outside every measurement window.
duration = 2416;
cut = duration/2;
for system = ["HD-EEG","EDF"]
    args = make_fixture(128,duration,0.44,8.2e-6);
    s = args{1};
    s.segment_index = 1;
    s.edf_duration_sec = duration;
    s.trigger_mode = "leading";
    s.last_pair_sec = 900;
    args{1} = s;
    args{2}.amplifier_interruptions = table();
    timing = fit_physiology_alignment(measure_physiology_lags(args{:}),duration,1);
    if system == "HD-EEG"
        [offset,rate] = hd_sample_map(s,duration);
        first = s.eeg_start_sample + round(offset+rate*cut);
        x = args{2}.EEG.data;
        lost = 310;
        args{2}.EEG.data = [x(:,1:first-1),x(:,first+lost:end),zeros(size(x,1),lost)];
        args{2}.amplifier_interruptions = table(first,first+1,"paired", ...
            'VariableNames',{'disconnect_latency','reconnect_latency','pairing_status'});
        expected = -lost/rate;
    else
        for c = 1:numel(args{6})
            fs = args{5}(c).samples_in_record/args{4}.data_record_duration;
            first = 1+((s.edf_start_sample-1)/args{3}.trigger_Fs+cut)*fs;
            lost = fs*160/256;
            x = args{6}{c}(:);
            args{6}{c} = [x(1:first-1);x(first+lost:end);zeros(lost,1)];
        end
        expected = 160/256;
    end
    w = measure_physiology_lags(args{:});
    [checks,failure] = detect_physiology_interruptions(w,s,args{2},[0 duration],timing);
    verifyEqual(testCase,failure.identifier,'detect_physiology_interruptions:TimingJump')
    jumps = checks(checks.is_failure,:);
    verifyEqual(testCase,height(jumps),3)
    verifyEqual(testCase,jumps.suspected_system,repmat(system,3,1))
    verifyEqual(testCase,jumps.step_sec,repmat(expected,3,1),'AbsTol',0.001)
    verifyTrue(testCase,all(jumps.before_sec < cut & jumps.after_sec > cut))
end
end

function testClinicalRestartOnOneTriggerClock(testCase)
% Two copies of the same broadband sources with a known timing step. All
% EDF clinical leads stop for 15.25 s while HD keeps its trigger clock.
duration = 1440;
gap = [1028.25 1043.5];
args = make_fixture(128,duration,.425,9e-6,.003,8.5e-6);
later = make_fixture(128,duration,1.407,9e-6,.003,8.5e-6);
seg = args{1};
seg.edf_duration_sec = duration;
seg.trigger_mode = "continuous";
args{1} = seg;
first = seg.eeg_start_sample+round(mean(gap)*500);
args{2}.EEG.data(:,first:end) = later{2}.EEG.data(:,first:end);
origin = (seg.edf_start_sample-1)/128;
extra = {'Fp1','Fp2','F3','F4','C3','C4','O1','O2','M1'};
for k = 1:numel(extra)
    args{5}(end+1) = args{5}(1);
    args{5}(end).signal_labels = extra{k};
    args{6}{end+1} = args{6}{1};
end
for k = 1:numel(args{6})
    fs = args{5}(k).samples_in_record/args{4}.data_record_duration;
    args{6}{k}(1+(origin+gap(1))*fs:(origin+gap(2))*fs) = 0;
end
r = detect_edf_restarts(args{1},args{3:6},"continuous");
assertEqual(testCase,r{:,:},[1 1 gap gap])
args{3}.clinical_outages_sec = origin+gap;
raw = measure_physiology_lags(args{:});
verifyTrue(testCase,all(raw.time_sec+18<=gap(1) | raw.time_sec-18>=gap(2)))
[w,clock] = recording_physiology_windows({raw},seg,128,[0 duration]);
clock.restarts = r;
verifyEmpty(testCase,detect_drift_zones(w,1,r))
fit = fit_recording_drift(w,clock,{},"continuous");
verifyEqual(testCase,fit.restarts.shift_sec,.982,'AbsTol',.001)
local = segment_physiology_timing(fit,clock,[0 duration]);
[input,labels] = truncate_eeg_segments(seg,args{2},{'VEOGL','M2','Fp2'},{},true);
[data,~,bounds] = resample_eeg_segments(input,seg,args{3},labels,false,local);
aligned = struct('data',data{1},'labels',{labels},'valid_range',bounds);
delivered = measure_physiology_lags(args{:},aligned);
after = recording_physiology_windows({delivered},seg,128,[0 duration]);
[delivery,confirmed] = verify_physiology_alignment(w,after,fit,duration,[]);
verifyLessThan(testCase,delivery.p95_abs_sec,.001)
report = verify_edf_restarts(w,fit,confirmed);
verifyEqual(testCase,report.status,"verified")
[output,mask] = concatenate_eeg_segments(data,seg,args{3},labels,bounds,r);
usable = usable_edf_mask(mask,seg,args{3},[0 duration]);
idx = 1+(origin+gap(1))*256:(origin+gap(2))*256;
verifyEqual(testCase,numel(idx),3904)
verifyFalse(testCase,any(usable(idx)))
verifyTrue(testCase,all(usable([idx(1)-1 idx(end)+1])))
verifyEqual(testCase,nnz(output(:,idx)),0)
end

function testCardiacOnlyVerificationOnResampledSamples(testCase)
% A dead E1 disables both EOG comparisons. The delivered cardiac row
% must pass through the same resampling map as the three HD outputs.
duration = 1270;
args = make_fixture(64,duration,-0.25,18e-6,0.013,42e-6);
args{6}{1}(:) = 0;
before = measure_physiology_lags(args{:});
fit = fit_physiology_alignment(before,duration,1);
verifyEqual(testCase,fit.reference,"ECG")
verifyEqual(testCase,fit.offset_sec,-0.25,'AbsTol',0.001)
verifyEqual(testCase,fit.drift_sec_per_sec,18e-6,'AbsTol',1e-6)
[segments,labels] = truncate_eeg_segments(args{1},args{2}, ...
    {'VEOGL','M2','Fp2'},{},true);
verifyEqual(testCase,labels,{'VEOGL','M2','Fp2','Lm-Rm'})
[data,~,range] = resample_eeg_segments(segments,args{1},args{3},labels,false,fit);
aligned.data = data{1};
aligned.labels = labels;
aligned.valid_range = range;
[after, quality] = measure_physiology_lags(args{:},aligned);
delivery = verify_physiology_alignment(before,after,fit,duration,1);
verifyLessThan(testCase,delivery.p95_abs_sec,0.001)
verifyGreaterThan(testCase,nnz(after.status=="edge"),0)
heart = quality.channel == "Lm-Rm" & quality.pair=="ECG";
verifyEqual(testCase, quality.status(heart)=="edge",after.status(after.pair=="ECG")=="edge")
% A delivery error must be caught even if the pre-resampling fit was good.
aligned.data(end,:) = circshift(aligned.data(end,:),32);
wrong = measure_physiology_lags(args{:},aligned);
verifyError(testCase,@() verify_physiology_alignment(before,wrong,fit,duration,1), ...
    'verify_physiology_alignment:ResidualDelay')
end

function testFittedClockMovesWindowPaddingAndInterpolationTogether(testCase)
% The first HD sample is 10 ms later than the first EDF pulse. Do not
% borrow earlier HD data to fill the first window's filter padding.
args = with_mastoid(make_fixture(128,126,0.35,0,0.010,-100e-6));
[w, q] = measure_physiology_lags(args{:});
verifyEqual(testCase, w.status, [repmat("edge",4,1); repmat("accepted",4,1)])
verifyTrue(testCase, all(q.status(q.time_sec == 33) == "edge"))
verifyEqual(testCase, w.delay_sec(5:8), repmat(0.35,4,1), 'AbsTol', 0.001)
end

function testUsableRangeKeepsFullClockAndRequiresFilterPadding(testCase)
args = make_fixture(128,306,-0.24,16e-6,0.012,60e-6);
full = measure_physiology_lags(args{:});
% Centers at 93 and 213 are inside the range but their padding is not.
[w, channels] = measure_physiology_lags(args{:},[],[61 245]);
verifyEqual(testCase,w,full(full.time_sec==153,:))
verifyEqual(testCase,channels.time_sec,repmat(153,15,1))
partial = measure_physiology_lags(args{:},[],[60 246]);
verifyEqual(testCase,partial,full(full.time_sec>=93 & full.time_sec<=213,:))
end

function testOverridesAndFaultyMastoid(testCase)
args = with_mastoid(make_fixture(64, 66, 0.14, 0));
args{2}.EEG.chanlocs(1).labels = 'ALT';
args{2}.EEG.chanlocs(2).labels = 'RD5';
args{2}.EEG.chanlocs(3).labels = 'R2';
args{7} = {'VEOGL','ALT'; 'M2','RD5'; 'Fp2','R2'};
w = measure_physiology_lags(args{:});
verifyTrue(testCase, all(w.status == "accepted"))
% A faulty M2 is below its rail, but exceeds the local voltage threshold.
args{6}{2} = args{6}{2} + 1100;
[w, quality] = measure_physiology_lags(args{:});
verifyEqual(testCase, w.status, ["bad signal"; "accepted"; "accepted"; "bad signal"])
verifyEqual(testCase, w.masked, logical([1;0;0;1]))
verifyEqual(testCase, w.delay_sec(2:3), [0.14; 0.14], 'AbsTol', 0.001)
verifyEqual(testCase, quality.channel(quality.system=="HD"), ...
    ["ALT";"RD5";"ALT";"R2";"Lm";"Rm";"Lm";"Rm"])
verifyEqual(testCase, quality.status(quality.channel=="M2"), repmat("high voltage",2,1))
verifyTrue(testCase, all(quality.status(quality.channel~="M2")=="ok"))
end

function testFlatInputAndFlatDifference(testCase)
args = with_mastoid(make_fixture(128, 66, 0.1, 0));
args{2}.EEG.data(2,:) = 42;
args{6}{3} = args{6}{1};
w = measure_physiology_lags(args{:});
verifyEqual(testCase, w.status, ["bad signal"; "flat difference"; "accepted"; "accepted"])
end

function testClippingIsLocalAndCheckedBeforeDecimation(testCase)
args = with_mastoid(make_fixture(64, 126, -0.1, 0));
args{6}{1}(25*256+1) = args{5}(1).physical_min;
% A near-rail sample on the skipped phase of 512 Hz ECG.
args{6}{4}(25*512+2) = args{5}(4).physical_max - 11720/65535;
[w, quality] = measure_physiology_lags(args{:});
verifyEqual(testCase, w.status, ["accepted"; "accepted"; "bad signal"; repmat("accepted",5,1)])
verifyEqual(testCase, w.masked, [true(2,1);false(6,1)])
verifyEqual(testCase, w.retained_fraction, [repmat(1-65/(60*256),2,1);0;ones(5,1)])
verifyEqual(testCase, w.delay_sec(1:2), [-.1;-.1], 'AbsTol', .001)
verifySize(testCase,quality,[30 5])
bad = quality(quality.status~="ok",:);
verifyEqual(testCase,bad.channel, ["E1";"E1";"ECG II"])
verifyEqual(testCase,bad.pair, ["EOG_M2";"EOG_bipolar";"ECG"])
verifyEqual(testCase,bad.status,repmat("clipped",3,1))
verifyEqual(testCase,bad.time_sec,repmat(33,3,1))
end

function testReportAllOffendingInputsBeforeCorrelation(testCase)
args = make_fixture(64,66,0,0);
args{2}.EEG.data(1,5000) = NaN;
args{2}.EEG.data(2,:) = 0;
args{6}{1}(5000) = args{5}(1).physical_max;
args{6}{2} = args{6}{2} + 1100;
[w, quality] = measure_physiology_lags(args{:});
verifyEqual(testCase,w.status,["bad signal";"bad signal";"accepted";"unavailable"])
verifyTrue(testCase,all(isnan(w.peak_r(1:2))))
m2 = quality(quality.pair=="EOG_M2",:);
verifyEqual(testCase,m2.system,["HD";"HD";"EDF";"EDF"])
verifyEqual(testCase,m2.channel,["VEOGL";"RD6";"E1";"M2"])
verifyEqual(testCase,m2.status,["nonfinite";"flat";"clipped";"high voltage"])
end

function testCommonVoltageOnBipolarInputsAndLocalProbes(testCase)
% In a 10 s probe a 2.3 s lag would discard almost a quarter of the EDF
% evidence without the extra HD context. Use integer lag samples so the
% discrete peak height is unaffected by sub-sample interpolation.
for shift = [-592 592]/256
    args = with_mastoid(make_fixture(128,66,shift,0));
    clean = measure_physiology_lags(args{:});
    for c = [1 2 3 5]
        args{6}{c} = args{6}{c}+1100;
    end
    [w,quality] = measure_physiology_lags(args{:});
    verifyEqual(testCase,w(3,:),clean(3,:))
    verifyEqual(testCase,w.masked,logical([1;1;0;1]))
    verifyEqual(testCase,w.retained_fraction,ones(4,1))
    verifyEqual(testCase,nnz(quality.status=="high voltage"),6)
    verifyEqual(testCase,w.status,repmat("accepted",4,1))
    verifyEqual(testCase,w.delay_sec,repmat(shift,4,1),'AbsTol',.001)
    for c = [1 5]
        args{6}{c}(1:2*256:end) = args{5}(c).physical_max;
    end
    for width = [10 20]
        local = measure_physiology_lags(args{:},[],[0 66],width);
        part = local(local.pair~="ECG",:);
        verifyEqual(testCase,height(part),3*60/width)
        verifyTrue(testCase,all(part.masked & part.status=="accepted"))
        verifyEqual(testCase,part.retained_fraction,repmat(1-65/512,height(part),1))
        verifyGreaterThan(testCase,min(abs(part.peak_r)),.99)
        verifyEqual(testCase,part.delay_sec,shift*ones(height(part),1),'AbsTol',.001)
    end
end
end

function testHalfRetainedAndRejectedMask(testCase)
args = with_mastoid(make_fixture(128,66,.65,0));
% Sparse rails and their +/-32 sample guards cover exactly half the window.
first = 1+256*((args{1}.edf_start_sample-1)/128+3);
last = 30*256-33;
args{6}{5}(first+[0:64:last last]) = args{5}(5).physical_min;
w = measure_physiology_lags(args{:});
verifyEqual(testCase,w.status(4),"accepted")
verifyTrue(testCase,w.masked(4))
verifyEqual(testCase,w.retained_fraction(4),.5)
verifyEqual(testCase,w.delay_sec(4),.65,'AbsTol',.001)
% One additional guarded sample on M2 leaves insufficient joint support.
args{6}{2}(first+last+1) = args{5}(2).physical_max;
[w,q] = measure_physiology_lags(args{:});
verifyEqual(testCase,w.status(4),"bad signal")
verifyTrue(testCase,w.masked(4))
verifyEqual(testCase,w.retained_fraction(4),.5-1/(60*256),'AbsTol',eps)
verifyTrue(testCase,isnan(w.peak_r(4)))
verifyEqual(testCase,q.status(q.pair=="Mastoid" & q.system=="EDF"),["clipped";"clipped"])
verifyEqual(testCase,w.status(1:3),repmat("accepted",3,1))
end

function testRailGuardsCoverSkippedNativePhaseAndFilterPadding(testCase)
args = with_mastoid(make_fixture(128,66,-.78,0));
for c = [2 5]
    x = args{6}{c};
    args{6}{c} = interp1(1:numel(x),x,1:.5:numel(x)+.5,'linear','extrap');
    args{5}(c).samples_in_record = 1024;
end
first = 1+512*((args{1}.edf_start_sample-1)/128+3);
% A rail just before the window, another on a skipped decimation phase.
args{6}{2}(first-1) = args{5}(2).physical_min;
args{6}{5}(first+10*512+1) = args{5}(5).physical_max-2930/65535;
w = measure_physiology_lags(args{:});
verifyEqual(testCase,w.status(4),"accepted")
verifyEqual(testCase,w.retained_fraction(4),1-(32+64)/(60*256),'AbsTol',eps)
verifyEqual(testCase,w.delay_sec(4),-.78,'AbsTol',.001)
% Reversing the spikes must leave no trace in the correlation.
args{6}{2}(first-1) = args{5}(2).physical_max;
args{6}{5}(first+10*512+1) = args{5}(5).physical_min;
other = measure_physiology_lags(args{:});
verifyEqual(testCase,w(4,:),other(4,:))
end

function testMaskedMastoidOnDeliveredSamples(testCase)
duration = 246;
args = with_mastoid(make_fixture(64,duration,.37,0));
args{6}{5}(100*256) = args{5}(5).physical_min;
before = measure_physiology_lags(args{:});
row = before.pair=="Mastoid" & before.masked;
verifyEqual(testCase,nnz(row),1)
verifyEqual(testCase,before.delay_sec(row),.37,'AbsTol',.001)
[segments,labels] = truncate_eeg_segments(args{1},args{2},{'VEOGL','M2','Fp2'},{},true);
timing = struct('offset_sec',.37,'drift_sec_per_sec',0);
[data,~,bounds] = resample_eeg_segments(segments,args{1},args{3},labels,false,timing);
aligned = struct('data',data{1},'labels',{labels},'valid_range',bounds);
[after,q] = measure_physiology_lags(args{:},aligned);
verifyEqual(testCase,after.status(row),"accepted")
verifyTrue(testCase,after.masked(row))
verifyEqual(testCase,after.retained_fraction(row),before.retained_fraction(row))
verifyEqual(testCase,after.delay_sec(row),0,'AbsTol',.001)
verifyEqual(testCase,q.channel(q.pair=="Mastoid" & q.time_sec==after.time_sec(row)), ...
    ["Lm-Rm";"M1";"M2"])
end

function testMastoidFlatMissingNonfiniteAndInvalid(testCase)
args = with_mastoid(make_fixture(128,66,.18,0));
args{6}{5} = args{6}{2};
args{6}{5}(5000) = args{5}(5).physical_max;
w = measure_physiology_lags(args{:});
verifyEqual(testCase,w.status(4),"flat difference")
args{6}{2}(:) = 0;
args{6}{5}(2500) = NaN;
[w,q] = measure_physiology_lags(args{:});
verifyEqual(testCase,w.status(4),"bad signal")
verifyFalse(testCase,w.masked(4))
verifyEqual(testCase,q.status(q.pair=="Mastoid" & q.system=="EDF"),["nonfinite";"flat"])
args{5}(5).physical_min = NaN;
[w,q] = measure_physiology_lags(args{:});
verifyEqual(testCase,w.status(4),"unavailable")
verifyEqual(testCase,q.status(q.channel=="M1"),"invalid range")
end

function testReportInvalidMetadataAndRateMismatch(testCase)
args = make_fixture(64,66,0,0);
args{5}(2).physical_dimension = 'mV';
args{5}(3).samples_in_record = 256;
args{6}{4}(end) = [];
[w, quality] = measure_physiology_lags(args{:});
verifyEqual(testCase,w.status,repmat("unavailable",4,1))
verifyEqual(testCase,quality.status(quality.channel=="M2"),repmat("invalid units",2,1))
verifyEqual(testCase,quality.status(quality.channel=="E2"),"invalid rate")
verifyEqual(testCase,quality.status(quality.channel=="ECG II"),"length mismatch")
verifyTrue(testCase,all(quality.status(quality.system=="HD")=="not checked"))
args{5}(3).samples_in_record = 1024;
args{6}{3} = repelem(args{6}{3},2);
[~, quality] = measure_physiology_lags(args{:});
edf = quality.system=="EDF" & quality.pair=="EOG_bipolar";
verifyEqual(testCase,quality.status(edf),repmat("rate mismatch",2,1))
end

function testAmbiguousPeriodicECG(testCase)
args = make_fixture(128, 66, 0, 0);
s = args{1};
rate = (s.eeg_end_sample - s.eeg_start_sample)/66;
hd = args{2}.EEG.data;
args{2}.EEG.data(4,:) = hd(5,:) + sin(2*pi*10*(0:size(hd,2)-1)/rate);
args{6}{4} = sin(2*pi*10*(0:numel(args{6}{4})-1)/512);
w = measure_physiology_lags(args{:});
verifyEqual(testCase, w.status, ["accepted"; "accepted"; "ambiguous"; "unavailable"])
verifyGreaterThan(testCase, w.competitor(3), 0.9)
end

function testOppositeLobesInTheSameHeartbeat(testCase)
args = make_fixture(128, 66, 0, 0);
hd = args{2}.EEG.data;
cardiac = hd(4,:)-hd(5,:);
args{2}.EEG.data(4,:) = hd(4,:) - circshift(cardiac,20);
w = measure_physiology_lags(args{:});
verifyEqual(testCase,w.status(3),"nearby ambiguity")
verifyGreaterThan(testCase,w.nearby_peak(3),0.90*abs(w.peak_r(3)))
end

function testMissingOrAmbiguousOptionalChannels(testCase)
args = make_fixture(64, 66, 0.25, 0);
args{2}.EEG.chanlocs(4).labels = 'unused';
[w, quality] = measure_physiology_lags(args{:});
verifyEqual(testCase, w.status, ["accepted"; "accepted"; "unavailable"; "unavailable"])
verifyEqual(testCase,quality.status(quality.channel=="Lm"),repmat("missing",2,1))
verifyEqual(testCase,quality.status(quality.channel=="M1"),"missing")
args{2}.EEG.chanlocs(4).labels = 'Lm';
args{5}(end+1) = args{5}(end);
args{6}{end+1} = args{6}{end};
[w, quality] = measure_physiology_lags(args{:});
verifyEqual(testCase, w.status, ["accepted"; "accepted"; "unavailable"; "unavailable"])
verifyEqual(testCase,quality.status(quality.channel=="ECG II"),"duplicate")
args{7} = {'M2','VEOGL'};
[w, quality] = measure_physiology_lags(args{:});
verifyEqual(testCase,w.status(1),"unavailable")
verifyEqual(testCase,nnz(quality.status=="same source"),2)
end

function args = with_mastoid(args)
% The fixture's native Lm-Rm measures the fourth independent source.
args{5}(5) = args{5}(2);
args{5}(5).signal_labels = 'M1';
args{6}{5} = args{6}{2}+reshape(args{6}{4}(1:2:end),[],1);
end

function args = make_fixture(trigger_rate, duration, delay, drift, intercept, trigger_drift)
% Independent broadband sources on a shared physical time axis. The HD
% clock differs from 500 Hz and both recordings have nonzero start indices.
hd_span = 500*duration + round(duration/20);
hd_prefix = 921;
edf_prefix = 4*trigger_rate + 17;
segment = table(hd_prefix+1, hd_prefix+1+hd_span, ...
    edf_prefix+1, edf_prefix+1+duration*trigger_rate, 'VariableNames', ...
    {'eeg_start_sample','eeg_end_sample','edf_start_sample','edf_end_sample'});
hd_samples = (0:hd_prefix+hd_span)-hd_prefix;
if nargin > 4
    segment.eeg_duration_sec = hd_span/500;
    segment.trigger_intercept_sec = intercept;
    segment.trigger_drift_sec_per_sec = trigger_drift;
    hd_t = intercept + (1+trigger_drift)*hd_samples/500;
else
    hd_t = hd_samples * duration/hd_span;
end
hd_t = (hd_t-delay)/(1+drift);
edf_t = (0:(duration+8)*512-1)/512 - edf_prefix/trigger_rate;
stream = RandStream('mt19937ar','Seed',123);
source = 12*randn(stream, (duration+20)*100, 4);
source_t = (0:size(source,1)-1)/100 - 10;
edf = interp1(source_t, source(:,1:3), edf_t(1:2:end), 'linear');
ecg = interp1(source_t, source(:,4), edf_t, 'linear');
signals = {edf(:,1), edf(:,2), edf(:,3), ecg};
hd = interp1(source_t, source, hd_t, 'linear').';
% Reverse EOG polarity and leave large, valid offsets on the HD leads.
EEG.data = [8000-hd(1,:); 3000-hd(2,:); -hd(3,:); hd(4,:)+hd(2,:); hd(2,:)];
EEG.chanlocs = struct('labels', {'VEOGL','RD6','R1','Lm','Rm'});
[eeg_input, edf_input] = initialize_alignment_inputs(EEG, 500, ...
    zeros(1,(duration+8)*trigger_rate), trigger_rate, 256);
header.data_record_duration = 2;
headers = struct('signal_labels', {'E1','M2','E2','ECG II'}, ...
    'physical_min', -1465, 'physical_max', 1465, 'digital_min', -32768, ...
    'digital_max', 32767, 'samples_in_record', 512, 'physical_dimension', 'uV');
headers(4).samples_in_record = 1024;
headers(4).physical_min = -5860;
headers(4).physical_max = 5860;
args = {segment, eeg_input, edf_input, header, headers, signals, {}};
end
