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

function testClinicalDropoutBetweenTriggers(testCase)
% As in sas_026, a simultaneous 15.25 s outage need not coincide with a
% dropped pulse. The paired trigger clock and its sampling grid stay intact.
args = fixture([70 85.25]);
args{1}(2,:) = [];
args{2}.DC_trace(1+[65 90]*128) = 50;
found = detect_edf_restarts(args{:});
verifyEqual(testCase,found{:,:},[1 1 [70 85.25 70 85.25]-10.125])
end

function testMixedRestartsIncludingOneAcrossScanBlocks(testCase)
args = fixture([12 23;75 205;212 225;294 305;350 363]);
found = detect_edf_restarts(args{:});
verifyEqual(testCase,found{:,:},[1 1 [12 23 12 23]-10.125; ...
    1 2 [75 205 100 200]-10.125; ...
    2 2 [212 225 212 225]-10.125; ...
    2 2 [294 305 294 305]-10.125; ...
    2 2 [350 363 350 363]-10.125])
end

function testRequiresMatchedSupportInContinuousMode(testCase)
args = fixture([70 199]);
args{6} = "leading";
[empty,flat] = detect_edf_restarts(args{:});
verifyEmpty(testCase,flat)
verifySize(testCase,empty,[0 6])
verifyClass(testCase,empty.flat_start_sec,'double')
args{6} = "continuous";
args{1}.edf_start_sample(2) = args{1}.edf_end_sample(1);
verifyEmpty(testCase,detect_edf_restarts(args{:}))
args{1}(2,:) = [];
verifyEmpty(testCase,detect_edf_restarts(args{:}))
end

function testOnlyInsideActualPairedTime(testCase)
% 10.125 s is the first measured pulse. A projected tail ending at
% 390 s must not extend the search beyond the actual final pair at 80 s.
args = fixture([3 6;25 26;90 93;220 222;393 395]);
[~,runs] = detect_edf_restarts(args{:});
verifyEqual(testCase,runs,[25 26;90 93;220 222]-10.125)
args{6} = "leading";
args{1}(2,:) = [];
args{1}.edf_end_sample = 1+390*128;
args{1}.last_pair_sec = 80-10.125;
[found,runs] = detect_edf_restarts(args{:});
verifyEmpty(testCase,found)
verifyEqual(testCase,runs,[25 26]-10.125)
end

function testShortOutageIndependentOfPulsePlacement(testCase)
% Replicate the 47 s outage inside the ~140 s gap in sas_004.
args = fixture([112 159]);
args{1}.edf_end_sample(1) = 1+60*128;
[found,flatlines] = detect_edf_restarts(args{:});
verifyEqual(testCase,found{:,:},[1 2 [112 159 60 200]-10.125])
verifyEqual(testCase,flatlines,[112 159]-10.125)
end

function testRepeatedLossInsideOneUnmatchedGap(testCase)
args = fixture([102 107;180 181]);
[found,flatlines] = detect_edf_restarts(args{:});
verifyEqual(testCase,flatlines,[102 107;180 181]-10.125)
verifyEqual(testCase,found{:,:},[1 2 [102 181 100 200]-10.125])
end

function testOneSecondAcrossBlockBoundaryAndNativeECG(testCase)
edge = 310.125;
flat = [125 126;edge-.5 edge+.5];
args = fixture(flat);
[found,runs] = detect_edf_restarts(args{:});
verifyEqual(testCase,runs,flat-10.125)
verifyEqual(testCase,found{:,:},[1 2 [flat(1,:) 100 200]-10.125;2 2 [flat(2,:) flat(2,:)]-10.125])
% The 512 Hz lead changes only at a sample between scalp observations.
args{5}{end}(125*512+2) = 9;
args{5}{7}(edge*256) = 3;
verifyEmpty(testCase,detect_edf_restarts(args{:}))
end

function testDurationIsSharedNativeTime(testCase)
% The ECG begins and ends a half frame later. Its exact 1 s overlap
% contains only 255 complete scalp frames.
args = fixture([60 61+1/256]);
args{5}{end}(60*512+1) = 1234;
args{5}{end}(61*512+2) = 1234;
[~,runs] = detect_edf_restarts(args{:});
verifyEqual(testCase,runs,[60 61]+1/512-10.125)
% Lose just one native ECG sample of overlap.
args{5}{end}(61*512+1) = 1234;
verifyEmpty(testCase,detect_edf_restarts(args{:}))
end

function testPartialNativeEdges(testCase)
args = fixture([190 200]);
args{5}{1}(190*256+1) = 9;
found = detect_edf_restarts(args{:});
verifyEqual(testCase,found.flat_start_sec,190+1/256-10.125)
args = fixture([230 240]);
args{5}{end}(230*512+1) = 9;
found = detect_edf_restarts(args{:});
verifyEqual(testCase,found.flat_start_sec,230+1/512-10.125)
args = fixture([90 210]);
args{5}{end}(90*512+(1:512)) = 1:512;
found = detect_edf_restarts(args{:});
verifyEqual(testCase,found.flat_start_sec,91-10.125)
args{5}{end}(91*512+1) = 99;
verifyEmpty(testCase,detect_edf_restarts(args{:}))
end

function testAmbiguousAcrossMultipleSegments(testCase)
args = fixture([80 320]);
args{1}.edf_end_sample(2) = 1+245*128;
args{1}(3,:) = {1+300*128,1+390*128};
verifyWarning(testCase,@()detect_edf_restarts(args{:}),'detect_edf_restarts:AmbiguousGap')
verifyEmpty(testCase,detect_edf_restarts(args{:}))
end

function testNoUnmatchedOrPartialLoss(testCase)
for limits = [0 10;8 70;0 200;90 400;368 398]'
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

function testIgnoreSubsecondRepeatsEvenInTriggerGap(testCase)
args = fixture([42 42+2/256;120 120.25;185 186-1/256;315 316-1/256]);
[found,runs,observed] = detect_edf_restarts(args{:});
verifyEmpty(testCase,found)
verifyEmpty(testCase,runs)
verifyEmpty(testCase,observed)
end

function testReportLongerECGClippingWithoutRestart(testCase)
% As in sas_011, one prolonged ECG rail overlaps two shorter scalp holds.
flat = [50 51.25;55 56.125];
args = fixture(flat);
args{5}{end}(42*512+1:57*512) = 32767;
[found,runs,observed] = detect_edf_restarts(args{:});
verifyEmpty(testCase,found)
verifyEmpty(testCase,runs)
verifyEqual(testCase,observed{:,1:2},flat-10.125)
verifyEqual(testCase,observed.assessment,repmat("different onset or recovery",2,1))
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
