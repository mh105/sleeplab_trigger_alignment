function tests = test_ecg_drift_positions
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testNativeIntervals(testCase)
c = struct('start_sec',[0;500]);
c.restarts = table(450,500,'VariableNames',{'gap_start_sec','gap_end_sec'});
s = table([1;1001],[500;500],'VariableNames',{'edf_start_sample','edf_duration_sec'});
edf = struct('trigger_Fs',2,'DC_trace',zeros(2000,1));
h = struct('data_record_duration',1);
meta = struct('signal_labels','Pos.','samples_in_record',1);
x = zeros(1000,1);
x(601:700) = 3;
x(801) = NaN;
p = struct('status',"accepted",'pair',"ECG",'candidate',table(2,'VariableNames',{'segment'}), ...
    'interval_sec',[100 200]);
terminal = p;
terminal.segment = 2;
terminal.interval_sec = [400 500];
turn = p;
turn.interval_sec = [90 210];
unknown = p;
unknown.interval_sec = [280 320];
restart = p;
restart.candidate.segment = 1;
restart.interval_sec = [420 480];
other = p;
other.pair = "Mastoid";
review = p;
review.status = "review";
probes = {turn,p,unknown,restart,other,review};
labels = ecg_drift_positions(probes,terminal,c,s,edf,h,meta,{x});
verifyEqual(testCase,[labels.probe],[0 2])
verifyEqual(testCase,[labels.era],[2 2])
verifyEqual(testCase,[labels.code],[0 3])
verifyEqual(testCase,labels(2).interval_sec,[600 700])
verifyEmpty(testCase,ecg_drift_positions(probes,terminal,c,s,edf,h,meta,{}))
end

function testScalpClockWithLocalECGValidation(testCase)
c = struct('start_sec',0,'duration_sec',12000,'usable_sec',[0 12000],'ecg_polarity',1);
s = table(1,12000,'VariableNames',{'edf_start_sample','edf_duration_sec'});
edf = struct('trigger_Fs',1,'DC_trace',zeros(12000,1));
h = struct('data_record_duration',1);
meta = struct('signal_labels','Pos.','samples_in_record',1);
x = repelem(repmat([3;6],10,1),600);
zone = [2570 2840 .025];
clock = struct('offset_sec',.4,'drift_sec_per_sec',3e-6,'zones',zone);
for high = [.007 .012 .017]
    t = repelem((30:60:12000)',2);
    pair = repmat(["EOG_M2";"ECG"],200,1);
    y = physiology_delay(clock,t)+(pair=="ECG").*(high-.006*(x(t)==6));
    w = table(t,t,ones(size(t)),pair,repmat("accepted",size(t)),.7*ones(size(t)),y, ...
        'VariableNames',{'time_sec','local_sec','segment','pair','status','peak_r','delay_sec'});
    [codes,episodes] = ecg_position_windows(w,s,edf,h,meta,{x},60);
    pos = struct('codes',codes,'episodes',episodes,'widths',60);
    t = (2425:10:2975)';
    b = table(t,repmat("ECG",size(t)),physiology_delay(clock,t)+high,.7*ones(size(t)), ...
        repmat("accepted",size(t)),'VariableNames',{'time_sec','pair','delay_sec','peak_r','status'});
    p = struct('pair',"ECG",'status',"accepted",'candidate',table(1,'VariableNames',{'segment'}), ...
        'interval_sec',[2420 2980],'before',b,'width_sec',10, ...
        'fit',struct('zone',zone,'baseline',[.4+high 3e-6]));
    pos.local = ecg_drift_positions({p},[],c,s,edf,h,meta,{x});
    f = fit_recording_drift(w,c,{p},"continuous",[],pos);
    verifyEqual(testCase,f.reference,"EOG_M2")
    verifyEqual(testCase,physiology_delay(f,t),physiology_delay(clock,t),'AbsTol',1e-10)
    if high>.010
        verifyEqual(testCase,ecg_drift_bias(f,1),high,'AbsTol',1e-10)
        verifyEqual(testCase,f.boundary_errors_sec,[0;0],'AbsTol',1e-10)
    else
        verifyEqual(testCase,ecg_drift_bias(f,1),0)
        verifyFalse(testCase,isfield(f,'secondary_ecg'))
    end
end
% A brief turn, even between grid centers, precludes the allowance.
x(2500) = 6;
pos.local = ecg_drift_positions({p},[],c,s,edf,h,meta,{x});
verifyError(testCase,@()fit_recording_drift(w,c,{p},"continuous",[],pos), ...
    'fit_physiology_alignment:LocalDisagreement')
end
