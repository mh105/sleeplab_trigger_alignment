function tests = test_detect_auxiliary_outages
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testShortOutageInLongGapWithNativeRates(testCase)
% As in sas_031, only 25.25 s of a 150.375 s trigger gap are flat.
args = fixture([139.25 164.5]);
found = detect_auxiliary_outages(args{:});
verifyEqual(testCase,found.Properties.VariableNames,{'before_segment','after_segment', ...
    'flat_start_sec','flat_end_sec','auxiliary_count'})
verifyEqual(testCase,found{:,:},[1 2 [139.25 164.5]-10.125 8])
verifyNotEqual(testCase,args{5}{1}(150*128),0) % nonzero physical voltage at digital zero
end

function testOtherTriggerNameAndIndependentEvidence(testCase)
args = fixture([139.25 164.5]);
args{4}(1).signal_labels = 'StimTracker';
args{7} = 'StimTracker';
args{4}(5:8) = [];
args{5}(5:8) = [];
found = detect_auxiliary_outages(args{:});
verifyEqual(testCase,found.auxiliary_count,4)
args{4}(4) = [];
args{5}(4) = [];
verifyEmpty(testCase,detect_auxiliary_outages(args{:}))
end

function testAgreedEdgesAndMinimumOverlap(testCase)
args = fixture([139.25 149.5]);
% TcCO2 starts one 4 Hz sample later than the other inputs.
args{5}{3}(1+139.25*4) = 12;
found = detect_auxiliary_outages(args{:});
verifyEqual(testCase,found{:,:},[1 2 [139.5 149.5]-10.125 8])
args{5}{4}(149.5*64) = 12;
verifyEmpty(testCase,detect_auxiliary_outages(args{:}))
args = fixture([139.25 164.5]);
args{5}{4}(139.25*64+(1:17)) = 12;
verifyEmpty(testCase,detect_auxiliary_outages(args{:}))
end

function testClinicalOutagesCannotBeBridged(testCase)
args = fixture([139.25 164.5]);
for j = 9:numel(args{4})
    changed = args;
    fs = args{4}(j).samples_in_record/2;
    changed{5}{j}(149*fs+(1:fs)) = 37;
    verifyEmpty(testCase,detect_auxiliary_outages(changed{:}))
end
% A separate clinical failure elsewhere inside the same gap also vetoes it.
for j = 9:numel(args{4})
    fs = args{4}(j).samples_in_record/2;
    args{5}{j}(80*fs+1:95*fs) = -1;
end
verifyEmpty(testCase,detect_auxiliary_outages(args{:}))
end

function testRejectAmbiguityOrPoorlyBracketedSilence(testCase)
for bounds = {[140 149.75],[60 100],[200 235],[66 90; 139.25 164.5],[20 40],[218 240]}
    args = fixture(bounds{1});
    verifyEmpty(testCase,detect_auxiliary_outages(args{:}))
end
args = fixture([139.25 164.5]);
for j = 1:8
    fs = args{4}(j).samples_in_record/2;
    for change = 1:4
        invalid = args;
        switch change
            case 1
                invalid{5}{j}(139.25*fs+1:164.5*fs) = 0; % physical zero
            case 2
                invalid{5}{j}(138.25*fs+(1:fs)) = 5;
            case 3
                invalid{5}{j}(164.5*fs+(1:fs)) = 6;
            case 4
                invalid{5}{j}(150*fs) = NaN;
        end
        verifyEmpty(testCase,detect_auxiliary_outages(invalid{:}))
    end
end
end

function testContinuousModeAndDistinctGapsOnly(testCase)
args = fixture([80 94;180 195]);
args{1}(3,:) = args{1}(2,:);
args{1}(2,:) = {1+100*128,1+150*128};
found = detect_auxiliary_outages(args{:});
verifyEqual(testCase,found{:,:},[1 2 [80 94]-10.125 8;2 3 [180 195]-10.125 8])
args{6} = "leading";
verifyEmpty(testCase,detect_auxiliary_outages(args{:}))
args{6} = "continuous";
args{1}(2:3,:) = [];
verifyEmpty(testCase,detect_auxiliary_outages(args{:}))
end

function testInvalidInputsCannotConfirmOutage(testCase)
args = fixture([139.25 164.5]);
for j = 1:12
    bad = args;
    switch j
        case 1
            bad{7} = 'Unknown';
        case 2
            bad{4}(2).signal_labels = 'TcPPG';
        case 3
            bad{4}(3).digital_min = NaN;
        case 4
            bad{4}(4).physical_max = bad{4}(4).physical_min;
        case 5
            bad{4}(1).samples_in_record = 64;
        case 6
            bad{5}{6}(end) = [];
        case 7
            bad{5}{end}(170*512) = Inf;
        case 8
            bad{4}(end) = []; bad{5}(end) = [];
        case 9
            bad{1}.edf_start_sample(2) = bad{1}.edf_end_sample(1);
        case 10
            bad{3}.data_record_duration = 0;
        case 11
            bad{4}(end).physical_dimension = 'mV';
        case 12
            bad{2}.trigger_Fs = 64;
    end
    verifyEmpty(testCase,detect_auxiliary_outages(bad{:}))
end
end

function args = fixture(flat)
segments = table(1+[10.125;215.5]*128,1+[65.125;249]*128, ...
    'VariableNames',{'edf_start_sample','edf_end_sample'});
edf = struct('trigger_Fs',128,'Fs',256,'DC_trace',zeros(250*128,1));
header.data_record_duration = 2;
meta = struct('signal_labels',{'TcPPG','TcSpO2','TcCO2','Oral-CO2','PAP Pres', ...
    'PAP Pt Flo','PAP TV','PAP Leak','Fp1','Fp2','F3','F4','C3','C4','O1','O2', ...
    'M1','M2','E1','E2','ECG II'},'physical_dimension','uV', ...
    'digital_min',-32768,'digital_max',32767,'physical_min',-10,'physical_max',90);
rates = [128 4 4 repmat(64,1,5) repmat(256,1,12) 512];
signals = cell(size(meta));
for j = 1:numel(meta)
    fs = rates(j);
    meta(j).samples_in_record = 2*fs;
    x = 4+mod(1:250*fs,17);
    if j<=8
        meta(j).physical_dimension = '%';
        meta(j).physical_min = -j;
        for gap = flat'
            x(1+gap(1)*fs:gap(2)*fs) = 0;
        end
        x = (x+32768)/65535 * (90+j)-j;
    end
    if mod(j,2)==1, x = x.'; end
    signals{j} = x;
end
args = {segments,edf,header,meta,signals,"continuous","TcPPG"};
end
