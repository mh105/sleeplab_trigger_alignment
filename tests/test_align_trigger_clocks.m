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

function testAuxiliaryCorrectionPreservesSupport(testCase)
[raw,pulses,h,e,gaps] = interrupted_dc(128,-0.25);
assertEqual(testCase,height(raw),2)
[s,r,g] = correct_auxiliary_clock(raw,pulses,h,e,gaps);
verifyEqual(testCase,height(s),1)
verifyEqual(testCase,s.trigger_count,227)
verifyEqual(testCase,g.missing_pulses,1)
% The synthetic EDF trigger times were rounded to the 128 Hz grid.
verifyEqual(testCase,g.shift_sec,-0.25,'AbsTol',0.5/e.trigger_Fs)
verifyEqual(testCase,s.trigger_drift_sec_per_sec,10e-6,'AbsTol',0.2e-6)
verifyEqual(testCase,s.eeg_end_sample,h.event_table.latency(end))
verifyEqual(testCase,s.edf_end_sample,e.event_table.latency(end))
verifyEqual(testCase,r{1}.time_sec,(e.event_table.latency-e.event_table.latency(1))/e.trigger_Fs)
verifyEqual(testCase,s.last_pair_sec,r{1}.time_sec(end))
verifyLessThan(testCase,max(abs(r{1}.residual_sec)),1/e.trigger_Fs)
verifyEqual(testCase,r{1}.auxiliary_shift_sec(end),g.shift_sec)
% The source position of the missing pulse follows the intact clock.
[offset,rate,~,dropped] = hd_sample_map(s,s.edf_duration_sec);
expected = h.event_table.latency(128)-s.eeg_start_sample;
verifyEqual(testCase,offset+rate*(1.000010*expected/h.Fs),expected,'AbsTol',1)
verifyEmpty(testCase,dropped)
end

function testAuxiliaryCumulativeStepsAndIndependentRuns(testCase)
[raw,pulses,h,e,gaps] = interrupted_dc([77;172],[0.25;-0.125]);
assertEqual(testCase,height(raw),3)
[s,r,g] = correct_auxiliary_clock(raw,pulses,h,e,gaps);
verifyEqual(testCase,s.trigger_count,226)
verifyEqual(testCase,g.cumulative_shift_sec,[0.25;0.125],'AbsTol',0.5/e.trigger_Fs)
verifyLessThan(testCase,max(abs(r{1}.residual_sec)),1/e.trigger_Fs)
% With no hardware evidence at gap 2, retain that gap and its bounds.
[s,r,g] = correct_auxiliary_clock(raw,pulses,h,e,gaps(1,:));
verifyEqual(testCase,s.segment_index,[1;2])
verifyEqual(testCase,s.edf_end_sample,raw.edf_end_sample([2;3]))
verifyEqual(testCase,s.eeg_start_sample,raw.eeg_start_sample([1;3]))
verifyEqual(testCase,s.trigger_intercept_sec(2),raw.trigger_intercept_sec(3)-g.shift_sec)
verifyEqual(testCase,r{2}.auxiliary_shift_sec,repmat(g.shift_sec,raw.trigger_count(3),1))
[s,r] = correct_auxiliary_clock(raw,pulses,h,e,gaps([],:));
verifyEqual(testCase,s,raw)
verifyEqual(testCase,r,pulses)
end

function testUnexplainedDCGapStops(testCase)
[a,p,h,e,g] = interrupted_dc(128,-0.25);
bad = h;
bad.amplifier_interruptions = table(a.eeg_end_sample(1)+1,NaN, ...
    'VariableNames',{'disconnect_latency','reconnect_latency'});
verifyError(testCase,@() correct_auxiliary_clock(a,p,bad,e,g),'correct_auxiliary_clock:AmplifierInterruption')
id = 'correct_auxiliary_clock:UncertainGap';
bad = h;
bad.event_table.latency(128) = bad.event_table.latency(128)+h.Fs;
verifyError(testCase,@() correct_auxiliary_clock(a,p,bad,e,g),id)
bad = h;
bad.event_table.type(128) = "64";
verifyError(testCase,@() correct_auxiliary_clock(a,p,bad,e,g),id)
bad = e;
bad.event_table.latency(128) = a.edf_start_sample(2)-1;
verifyError(testCase,@() correct_auxiliary_clock(a,p,h,bad,g),id)
g.flat_start_sec = g.flat_start_sec+15;
verifyError(testCase,@() correct_auxiliary_clock(a,p,h,e,g),id)
end

function testAuxiliaryIncompatibleRatesStop(testCase)
[a,p,h,e,g] = interrupted_dc(128,-0.25);
% Both runs are internally linear but their rates cannot be combined.
p{2}.time_sec = p{2}.time_sec+40e-6*p{2}.eeg_elapsed_sec;
verifyError(testCase,@() correct_auxiliary_clock(a,p,h,e,g),'extract_segments:NonlinearClockDrift')
end

function [raw,pulses,h,e,gaps] = interrupted_dc(missing,steps)
[h,e] = inputs(228,228);
flat = (e.event_table.latency(missing)-e.event_table.latency(1))/e.trigger_Fs;
for k=1:numel(missing)
    rows = missing(k)+1:height(e.event_table);
    e.event_table.latency(rows) = e.event_table.latency(rows)+steps(k)*e.trigger_Fs;
end
e.event_table(missing,:) = [];
[raw,pulses,~,h,e] = align_trigger_clocks(h,e);
h.amplifier_interruptions = table();
s = (1:numel(missing))';
gaps = table(s,s+1,flat-10,flat+10,8*ones(size(s)), ...
    'VariableNames',{'before_segment','after_segment','flat_start_sec','flat_end_sec','auxiliary_count'});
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
