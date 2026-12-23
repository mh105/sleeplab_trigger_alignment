function tests = test_usable_range
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
testCase.addTeardown(@set,groot,'defaultFigureVisible',get(groot,'defaultFigureVisible'))
set(groot,'defaultFigureVisible','off')
end

function testTerminalFailureOnlyShortensLastSegmentAndUsesFittedClock(testCase)
[segment,input,mapping] = fixture();
input = fail_from(input,1200,9);
% A nonzero trigger intercept moves the HD failure to just before a
% minute boundary. Round down only after converting to the EDF clock.
segment.trigger_intercept_sec = -0.01;
previous = segment;
previous.eeg_start_sample = 1;
previous.eeg_end_sample = segment.eeg_start_sample-2;
previous.edf_duration_sec = 12;
[ranges,q] = detect_usable_range([previous; segment],input,mapping);
verifyEqual(testCase,ranges,[0 12; 0 1080])
verifyEqual(testCase,q.onset_sec,1199.99,'AbsTol',1e-8)
verifyEqual(testCase,q.bad_count(1200:1201),[0 9])
verifyEqual(testCase,q.cutoff_sec,1080)
h = plot_usable_range(q,'test_028',2);
testCase.addTeardown(@delete,h)
verifyNotEmpty(testCase,findall(h,'Tag','usable_range_sources'))
verifyNotEmpty(testCase,findall(h,'Tag','usable_range_counts'))
end

function testRecoveryEvenAfterFinalTriggerPreservesFullRange(testCase)
[segment,input,mapping] = fixture();
for recovery = [1450 2050]
    hd = fail_from(input,250,11);
    k = hd.first + hd.Fs*recovery;
    hd.EEG.data(:,k:end) = input.EEG.data(:,k:end);
    [ranges,q] = detect_usable_range(segment,hd,mapping);
    verifyEqual(testCase,ranges,[0 2000])
    verifyEmpty(testCase,q)
end
end

function testEarlierLongLossDoesNotHideRecoveryBeforeShortTerminalLoss(testCase)
[segment,input,mapping] = fixture();
hd = fail_from(input,250,11);
idx = input.first + input.Fs*1300 : input.first + input.Fs*1500-1;
hd.EEG.data(:,idx) = input.EEG.data(:,idx);
verifyEqual(testCase,detect_usable_range(segment,hd,mapping),[0 2000])
% With a long terminal loss, preserve the entire recovery and earlier gap.
idx = input.first + input.Fs*1100 : input.first + input.Fs*1250-1;
hd = fail_from(input,250,11);
hd.EEG.data(:,idx) = input.EEG.data(:,idx);
verifyEqual(testCase,detect_usable_range(segment,hd,mapping),[0 1140])
end

function testInsufficientEvidenceForTerminalFailure(testCase)
[segment,input,mapping] = fixture();
for example = [1401 11; 450 8].'
    hd = fail_from(input,example(1),example(2));
    verifyEqual(testCase,detect_usable_range(segment,hd,mapping),[0 2000])
end
% Reusing one of eight abnormal sources must not cast a ninth vote.
mapping{11,2} = mapping{1,2};
verifyEqual(testCase,detect_usable_range(segment,hd,mapping),[0 2000])
hd = fail_from(input,900,11);
hd.EEG.chanlocs(1).labels = 'missing';
verifyEqual(testCase,detect_usable_range(segment,hd,mapping),[0 2000])
end

function testFullyFailedSegmentCannotPassOnIndependentECG(testCase)
[segment,input,mapping] = fixture();
for onset = [0 75]
    hd = fail_from(input,onset,11);
    verifyError(testCase,@() detect_usable_range(segment,hd,mapping), ...
        'detect_usable_range:NoUsableData')
end
end

function testFullyFailedShortSegmentCannotInheritTiming(testCase)
[segment,input,mapping] = fixture();
segment.trigger_mode = "continuous";
segment.eeg_end_sample = input.first+840*input.Fs;
segment.eeg_duration_sec = 840;
segment.edf_duration_sec = 840;
hd = fail_from(input,0,11);
verifyError(testCase,@()detect_usable_range(segment,hd,mapping), ...
    'detect_usable_range:NoUsableData')
segment.trigger_mode = "leading";
verifyError(testCase,@()detect_usable_range(segment,hd,mapping), ...
    'detect_usable_range:NoUsableData')
end

function testSampleMaskRespectsEdgesGapsAndFractionalSeconds(testCase)
segments = table([3;15],[4;3],'VariableNames',{'edf_start_sample','edf_duration_sec'});
edf = struct('Fs',4,'trigger_Fs',2);
matched = false(1,44);
matched([6:21 29:40]) = true;
[full,idx] = usable_edf_mask(matched,segments,edf,[0 4; 0 3]);
verifyEqual(testCase,full,matched)
verifyEqual(testCase,idx,[6 21;29 40])
[mask,idx] = usable_edf_mask(matched,segments,edf,[0.6 3; 1 2.1]);
verifyEqual(testCase,find(mask),[8:16 33:37])
verifyEqual(testCase,idx,[8 16;33 37])
verifyError(testCase,@() usable_edf_mask(matched,segments,edf,[0 0.1; 0 3]), ...
    'usable_edf_mask:EmptyRange')
end

function [segment,input,mapping] = fixture()
fs = 8;
input.Fs = fs;
input.first = 20*fs+1;
mapping = get_hd_eeg_channel_mapping({});
input.EEG.chanlocs = struct('labels',mapping(:,2));
input.EEG.data = repmat([-10 10],11,fs*2120/2);
segment = table(input.first,input.first+2000*fs,2000,2000,0,0, ...
    'VariableNames',{'eeg_start_sample','eeg_end_sample','eeg_duration_sec', ...
    'edf_duration_sec','trigger_intercept_sec','trigger_drift_sec_per_sec'});
end

function input = fail_from(input,second,n)
idx = input.first+input.Fs*second:size(input.EEG.data,2);
input.EEG.data(1:4,idx) = 0;
input.EEG.data(5:n,idx) = 30*input.EEG.data(5:n,idx);
end
