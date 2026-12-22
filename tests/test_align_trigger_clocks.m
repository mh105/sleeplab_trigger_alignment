function tests = test_align_trigger_clocks
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
testCase.addTeardown(@set,groot,'defaultFigureVisible',get(groot,'defaultFigureVisible'))
set(groot,'defaultFigureVisible','off')
end

function testCompleteMatchRetainsObservedBounds(testCase)
[h,e] = inputs(228,228);
[seg,r,mode] = align_trigger_clocks(h,e);
verifyEqual(testCase,mode,"continuous")
verifyEqual(testCase,seg.trigger_count,228)
verifyEqual(testCase,seg.last_pair_sec,seg.edf_duration_sec)
verifyEqual(testCase,seg.edf_end_sample,e.event_table.latency(end))
verifyEqual(testCase,height(r{1}),228)
end

function testLeadingEDFPulsesOnlyFitObservedTimes(testCase)
[h,e] = inputs(228,28);
[s,r,mode,~,~,f,g] = align_trigger_clocks(h,e,true);
testCase.addTeardown(@close,[f g])
verifyEqual(testCase,mode,"leading")
verifyEqual(testCase,s.trigger_mode,mode)
verifyEqual(testCase,s.trigger_count,28)
verifyEqual(testCase,height(r{1}),28)
verifyEqual(testCase,s.last_pair_sec,r{1}.time_sec(end))
verifyGreaterThan(testCase,s.edf_duration_sec,5*s.last_pair_sec)
verifyEqual(testCase,s.eeg_end_sample,h.event_table.latency(end))
verifyEqual(testCase,s.trigger_drift_sec_per_sec,10e-6,'AbsTol',2e-6)
verifyEqual(testCase,s.edf_end_sample,s.edf_start_sample+round(e.trigger_Fs* ...
    (s.trigger_intercept_sec+(1+s.trigger_drift_sec_per_sec)*s.eeg_duration_sec)))
verifyTrue(testCase,all(isgraphics([f g],'figure')))
end

function testLeadingHDOrBoth(testCase)
for counts = [28 228; 28 28; 39 28]'
    [h,e] = inputs(counts(1),counts(2));
    [s,r,mode] = align_trigger_clocks(h,e);
    verifyEqual(testCase,mode,"leading")
    verifyEqual(testCase,height(r{1}),28)
    verifyLessThanOrEqual(testCase,s.eeg_end_sample,h.EEG.pnts)
    verifyLessThanOrEqual(testCase,s.edf_end_sample,numel(e.DC_trace))
    if counts(2)==228
        verifyEqual(testCase,s.edf_end_sample,e.event_table.latency(end))
    else
        verifyLessThanOrEqual(testCase,h.EEG.pnts-s.eeg_end_sample,1)
    end
end
end

function testProjectionStaysWithinShorterFile(testCase)
[h,e] = inputs(228,28);
e.DC_trace = e.DC_trace(1:round(8500*e.trigger_Fs));
s = align_trigger_clocks(h,e);
verifyLessThanOrEqual(testCase,s.edf_end_sample,numel(e.DC_trace))
verifyGreaterThan(testCase,s.edf_end_sample,numel(e.DC_trace)-120*e.trigger_Fs)
verifyTrue(testCase,ismember(s.eeg_end_sample,h.event_table.latency))
end

function testInsufficientOrAmbiguousEvidenceStops(testCase)
[h,e] = inputs(228,12);
verifyError(testCase,@() align_trigger_clocks(h,e),'align_trigger_clocks:InsufficientEvidence')
[h,e] = inputs(228,28);
e.rejected_after_validation_count = 1;
verifyError(testCase,@() align_trigger_clocks(h,e),'align_trigger_clocks:AmbiguousStart')
e.rejected_after_validation_count = 0;
h.validation_end_latency = h.validation_end_latency-2908*h.Fs;
verifyError(testCase,@() align_trigger_clocks(h,e),'align_trigger_clocks:AmbiguousStart')
end

function testUnmatchedInternalGapOrRecoveryStops(testCase)
[h,e] = inputs(228,28);
e.event_table.latency(17:end) = e.event_table.latency(17:end)+5;
verifyError(testCase,@() align_trigger_clocks(h,e),'align_trigger_clocks:Mismatch')
[h,e] = inputs(228,28);
h.event_table.latency(89:end) = h.event_table.latency(89:end)+500;
verifyError(testCase,@() align_trigger_clocks(h,e),'align_trigger_clocks:BrokenSchedule')
% Sparse, late resumption cannot be treated as silence.
[h,e] = inputs(228,28);
e.event_table.latency(end) = e.event_table.latency(end)+600*e.trigger_Fs;
verifyError(testCase,@() align_trigger_clocks(h,e),'align_trigger_clocks:Mismatch')
end

function testSmallPerIntervalErrorsCannotHideNonlinearDrift(testCase)
[h,e] = inputs(228,28);
% One trigger sample of accumulated error per interval, then back down.
e.event_table.latency = 1+e.trigger_Fs*(100+(h.event_table.latency(1:28)-1)/h.Fs) ...
    +[0:13 13:-1:0]';
verifyError(testCase,@() align_trigger_clocks(h,e),'extract_segments:NonlinearClockDrift')
end

function [h,e] = inputs(nh,ne)
% An entire task cycle, including its final interval, repeats every 50 events.
dt = [1;1;1;(37:82)';1];
t = [0;cumsum(repmat(dt,5,1))];
codes = repmat([repmat("64",4,1);repmat("63",46,1)],5,1);
h.Fs = 500;
h.EEG.pnts = (20+t(228)+30)*h.Fs;
h.event_table = table(1+round((20+t(1:nh))*h.Fs),codes(1:nh), ...
    'VariableNames',{'latency','type'});
h.validation_end_latency = 1+10*h.Fs;
e.Fs = 256;
e.trigger_Fs = 128;
e.DC_trace = zeros(1,(120+t(228)+45)*e.trigger_Fs,'single');
e.event_table = table(1+round((120+1.000010*t(1:ne))*e.trigger_Fs),codes(1:ne), ...
    'VariableNames',{'latency','type'});
e.validation_sequence_count = 1;
e.last_validation_end_latency = 1+110*e.trigger_Fs;
e.validation_sequences = table(1+107*e.trigger_Fs,e.last_validation_end_latency, ...
    'VariableNames',{'start_latency','end_latency'});
e.rejected_after_validation_count = 0;
e.pre_authoritative_validation_event_count = 0;
end
