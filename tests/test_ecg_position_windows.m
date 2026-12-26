function tests = test_ecg_position_windows
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testNativeClockAndWholeWindows(testCase)
% At 2 Hz, sample 123 at EDF second 61 changes from code 0 to 4.
% The first matched trigger is at EDF second 1+1/128.
args = fixture([90;30;30;89.9921875;91]);
args{2}.edf_start_sample = 130;
args{6}{2}(123:end) = 4;
[codes,episodes] = ecg_position_windows(args{:});
verifyEqual(testCase,codes,[4;NaN;NaN;4;4])
verifyEqual(testCase,episodes,[1;NaN;NaN;1;1])
% With an integral origin, 61 s is exactly the first window's right
% boundary. The next window starts at the first sample of the new state.
args{2}.edf_start_sample = 129;
args{6}{2} = args{6}{2}.';
[codes,episodes] = ecg_position_windows(args{:});
verifyEqual(testCase,codes,[4;0;0;NaN;4])
verifyEqual(testCase,episodes,[2;1;1;NaN;2])
end

function testInterruptedAndRepeatedPositions(testCase)
args = fixture([30;90;150;210;270;330]);
args{6}{2}(220) = NaN;
args{6}{2}(481:600) = 6;
[codes,episodes] = ecg_position_windows(args{:});
verifyEqual(testCase,codes,[0;NaN;0;0;6;0])
verifyEqual(testCase,episodes,[1;NaN;2;2;3;4])
% Missing native samples and a brief turn between windows still break runs.
args = fixture([30;150;270]);
args{6}{2}(220) = Inf;
args{6}{2}(400) = 4;
[codes,episodes] = ecg_position_windows(args{:});
verifyEqual(testCase,codes,[0;0;0])
verifyEqual(testCase,episodes,[1;2;3])
end

function testSeparateSegmentsAndOutages(testCase)
args = fixture([30;90;150;15;45;90]);
args{1}.segment(4:end) = 2;
args{2} = table([1;1+128*240],[180;90], ...
    'VariableNames',{'edf_start_sample','edf_duration_sec'});
args{3}.clinical_outages_sec = [99 110;270 271];
[codes,episodes] = ecg_position_windows(args{:},[60;30]);
verifyEqual(testCase,codes,[0;NaN;0;0;NaN;NaN])
verifyEqual(testCase,episodes,[1;NaN;2;3;NaN;NaN])
% Even when the caller has already excluded the overlapping window,
% the two sides of the outage must be kept separate.
args{1}(2,:) = [];
args{5}(2).signal_labels = 'position';
[~,episodes] = ecg_position_windows(args{:},[60;30]);
verifyEqual(testCase,episodes,[1;2;3;NaN;NaN])
end

function testOptionalInput(testCase)
args = fixture([30;30]);
args{5}(2).signal_labels = ' POS ';
[codes,episodes] = ecg_position_windows(args{:});
verifyEqual(testCase,codes,zeros(2,1))
verifyEqual(testCase,episodes,ones(2,1))
for variant = 1:7
    bad = args;
    switch variant
        case 1, bad{5}(1).signal_labels = 'Position';
        case 2, bad{5}(2).signal_labels = 'Other';
        case 3, bad{6}{2}(end) = [];
        case 4, bad{5}(2).samples_in_record = NaN;
        case 5, bad{4}.data_record_duration = [];
        case 6, bad{6}{2} = zeros(2,400);
        case 7, bad{6} = {};
    end
    [codes,episodes] = ecg_position_windows(bad{:});
    verifyEqual(testCase,codes,nan(2,1))
    verifyEqual(testCase,episodes,nan(2,1))
end
end

function args = fixture(local_sec)
segment = ones(size(local_sec));
windows = table(segment,local_sec);
segments = table(1,400,'VariableNames',{'edf_start_sample','edf_duration_sec'});
edf = struct('trigger_Fs',128,'DC_trace',zeros(1,400*128));
header.data_record_duration = 2;
meta = struct('signal_labels',{'Mvmt','Pos.'},'samples_in_record',{2,4});
args = {windows,segments,edf,header,meta,{ones(400,1),zeros(1,800)}};
end
