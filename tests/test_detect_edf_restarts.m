function tests = test_detect_edf_restarts
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testDifferentNativeRatesAndEarlierClinicalLoss(testCase)
% Clinical samples stop before the final DC pulse, recover a little before
% the next one and have lead-specific constant values.
args = fixture([70 199]);
found = detect_edf_restarts(args{:});
verifyEqual(testCase,found.Properties.VariableNames,{'before_segment','after_segment', ...
    'flat_start_sec','flat_end_sec','gap_start_sec','gap_end_sec'})
verifyEqual(testCase,found{:,:},[1 2 [70 199 100 200]-10.125])
end

function testTwoRestartsOnSameClock(testCase)
args = fixture([70 199;260 350]);
args{1}.edf_end_sample(2) = 1+260*128;
args{1}(3,:) = {1+350*128,1+395*128};
found = detect_edf_restarts(args{:});
verifyEqual(testCase,found{:,:},[1 2 [70 199 100 200]-10.125; ...
    2 3 [260 350 260 350]-10.125])
end

function testRequiresAdjacentGapInContinuousMode(testCase)
args = fixture([70 199]);
args{6} = "leading";
empty = detect_edf_restarts(args{:});
verifySize(testCase,empty,[0 6])
verifyClass(testCase,empty.flat_start_sec,'double')
args{6} = "continuous";
args{1}.edf_start_sample(2) = args{1}.edf_end_sample(1);
verifyEmpty(testCase,detect_edf_restarts(args{:}))
args{1}(2,:) = [];
verifyEmpty(testCase,detect_edf_restarts(args{:}))
end

function testExactCoverageDurationAndEdgeLimits(testCase)
args = fixture([120 200]);
verifyEqual(testCase,height(detect_edf_restarts(args{:})),1)
args = fixture([120.125 200]);
verifyEmpty(testCase,detect_edf_restarts(args{:}))
args = fixture([140 200]);
args{1}.edf_end_sample(1) = 1+140*128;
verifyEqual(testCase,height(detect_edf_restarts(args{:})),1)
% The shared interval, not the individual flatline durations, must reach 60 s.
args{5}{1}(140*256+1) = 9;
verifyEmpty(testCase,detect_edf_restarts(args{:}))
args = fixture([90 210]);
args{5}{end}(90*512+(1:512)) = 1:512;
found = detect_edf_restarts(args{:});
verifyEqual(testCase,found.flat_start_sec,91-10.125)
args{5}{end}(91*512+1) = 99;
verifyEmpty(testCase,detect_edf_restarts(args{:}))
end

function testNoUnrelatedShortOrPartialLoss(testCase)
for limits = [12 80;105 125;0 200;90 400;230 350]'
    args = fixture(limits.');
    verifyEmpty(testCase,detect_edf_restarts(args{:}))
end
args = fixture([70 199]);
for i = 1:13
    bad = args;
    bad{5}{i}(150*256+1) = NaN; % ECG at 512 Hz also includes this sample
    verifyEmpty(testCase,detect_edf_restarts(bad{:}))
end
args{5}{4}(:) = 0;
verifyEmpty(testCase,detect_edf_restarts(args{:}))
end

function testRequireWorkingLeadsBeforeAndAfter(testCase)
for edge = [69 199]
    args = fixture([70 199]);
    args{5}{9}(edge*256+(1:256)) = 999;
    verifyEmpty(testCase,detect_edf_restarts(args{:}))
end
args = fixture([70 199]);
args{5}{end}(199*512+(1:512)) = NaN;
verifyEmpty(testCase,detect_edf_restarts(args{:}))
args = fixture([70 199]);
args{5}{2}(154*256+1) = args{5}{2}(154*256+1)+1e-8;
verifyEmpty(testCase,detect_edf_restarts(args{:}))
end

function testInvalidMetadataCannotConfirmRestart(testCase)
args = fixture([70 199]);
for k = 1:7
    bad = args;
    switch k
        case 1
            bad{4}(end) = [];
        case 2
            bad{4}(end+1) = bad{4}(2);
        case 3
            bad{5}{10}(end) = [];
        case 4
            bad{4}(4).physical_dimension = 'mV';
        case 5
            bad{4}(end).samples_in_record = NaN;
        case 6
            bad{4}(2).samples_in_record = 128;
        case 7
            bad{3}.data_record_duration = 0;
    end
    verifyEmpty(testCase,detect_edf_restarts(bad{:}))
end
end

function args = fixture(flat)
segments = table(1+[10.125;200]*128,1+[100;390]*128, ...
    'VariableNames',{'edf_start_sample','edf_end_sample'});
edf = struct('trigger_Fs',128,'Fs',256,'DC_trace',zeros(1,400*128));
header.data_record_duration = 2;
meta = struct('signal_labels',{'Fp1','F4','C4','M1','O1','O2','M2', ...
    'C3','F3','E1','E2','Fp2','ECG II'},'physical_dimension','uV');
signals = cell(1,numel(meta));
for i = 1:numel(meta)
    fs = 256*(1+(i==numel(meta)));
    meta(i).samples_in_record = 2*fs;
    x = 1:400*fs;
    for interval = flat'
        x(1+interval(1)*fs:interval(2)*fs) = -i;
    end
    if mod(i,2)==0, x = x.'; end
    signals{i} = x;
end
args = {segments,edf,header,meta,signals,"continuous"};
end
