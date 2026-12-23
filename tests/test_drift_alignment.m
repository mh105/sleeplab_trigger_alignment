function tests = test_drift_alignment
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testFromOriginalSignalsThroughDelivery(testCase)
% Only the input waveforms carry the boundaries. The detector must find
% them, estimate signed changes and verify the actual interpolated samples.
for delta = [.010 -.048]
    duration = 2100;
    segment = table(1,1+duration*128,1,1+duration*500,duration, ...
        'VariableNames',{'edf_start_sample','edf_end_sample', ...
        'eeg_start_sample','eeg_end_sample','edf_duration_sec'});
    edf = struct('Fs',256,'trigger_Fs',128,'DC_trace',zeros(1,(duration+1)*128));
    header.data_record_duration = 1;
    meta = struct('signal_labels','ECG II','physical_dimension','uV','samples_in_record',512, ...
        'physical_min',-5860,'physical_max',5860,'digital_min',-32768,'digital_max',32767);
    signals = {700*waveform((0:(duration+1)*512-1)/512)};
    u = 945;
    v = u+60;
    if delta<0, v = u+300; end
    edges = [-1 u v duration+1];
    lookup = edges+.43+edges*8e-6+delta*[0 0 1 1];
    hd = 15*waveform(interp1(lookup,edges,(0:duration*500)/500));
    eeg.EEG.chanlocs = struct('labels',{'Lm','Rm'});
    reference = .1*sin((0:duration*500)/500);
    eeg.EEG.data = [hd+reference;reference];
    interval = [0 duration];
    w = measure_physiology_lags(segment,eeg,edf,header,meta,signals,{},[],interval);
    [w,sign_ecg] = filter_ecg_polarity(w);
    [pooled,clock] = recording_physiology_windows({w},segment,128,interval);
    c = detect_drift_zones(pooled,sign_ecg);
    assertEqual(testCase,height(c),1)
    probe = refine_drift_zone(c,interval,sign_ecg,segment,eeg,edf,header,meta,signals,{});
    assertEqual(testCase,probe.status,"accepted",probe.reason)
    verifyEqual(testCase,probe.width_sec,.25)
    fit = fit_recording_drift(pooled,clock,{probe});
    verifyEqual(testCase,fit.zones(1:2),[u v],'AbsTol',4)
    verifyEqual(testCase,fit.zones(3),delta,'AbsTol',.001)
    timing = segment_physiology_timing(fit,clock,interval);
    [out,~,range] = resample_eeg_segments({hd},segment,edf,{'Lm-Rm'},false,timing);
    delivered = struct('data',out{1},'labels',{{'Lm-Rm'}},'valid_range',range);
    fine = measure_qrs_delays(segment,[],edf,header,meta,signals,{},delivered, ...
        probe.interval_sec,0,sign_ecg);
    [summary,failure] = verify_drift_zone(probe.before,fine,fit.zones,probe.width_sec);
    verifyEmpty(testCase,failure)
    verifyLessThan(testCase,max(summary.p95_abs_sec),.001)
end
end

function y = waveform(t)
% Vary successive intervals so a neighboring beat is a poor match.
phase = t+.075*sin(1.7*t)+.062*sin(2.25*t);
d = mod(phase+.5,1)-.5;
y = exp(-(d/.015).^2)-.25*exp(-((d+.026)/.012).^2)+.01*sin(2*pi*13.3*t);
end
