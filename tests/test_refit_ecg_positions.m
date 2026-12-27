function tests = test_refit_ecg_positions
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function [f,w,b,clock] = example()
t = (30:60:12000)';
ep = ceil(t/600);
state = 3+3*mod(ep,2);
bias = .006+.010*(state==3);
clock = struct('offset_sec',.3,'drift_sec_per_sec',2e-6,'zones',[4200 7200 .007]);
y = physiology_delay(clock,t)+bias;
w = table(t,ones(size(t)),repmat("ECG",size(t)),y,ones(size(t)),repmat("accepted",size(t)), ...
    'VariableNames',{'time_sec','segment','pair','delay_sec','peak_r','status'});
w.local_sec = t;
f = fit_physiology_alignment(w,12000,[],[0 12000],clock.zones);
f.ecg_position = ecg_position_report(w,f,state,ep,60);
k = (1:10:height(w))';
b = table(repmat("Mastoid",size(k)),ones(size(k)),state(k),ep(k),ceil(t(k)/1200), ...
    t(k),t(k+9),10*ones(size(k)),bias(k),repmat("confirmed",size(k)), ...
    'VariableNames',{'pair','segment','code','episode','bin','start_sec','end_sec','windows','bias_sec','status'});
end

function testClockHasNoPositionKnots(testCase)
[f,w,b,clock] = example();
[new,est] = refit_ecg_positions(f,w,b);
assertNotEmpty(testCase,new)
verifyEqual(testCase,new.zones,clock.zones)
verifyEqual(testCase,new.offset_sec,clock.offset_sec,'AbsTol',1e-10)
verifyEqual(testCase,new.drift_sec_per_sec,clock.drift_sec_per_sec,'AbsTol',1e-10)
verifyEqual(testCase,est.bias_ms,[16;6],'AbsTol',1e-9)
verifyLessThan(testCase,new.ecg_position.scored_p95_sec,1e-10)
verifyTrue(testCase,new.review_required) % a second pass must still confirm
after = w;
after.delay_sec = w.delay_sec-physiology_delay(clock,w.time_sec);
[delivery,~,failure] = verify_physiology_alignment(w,after,new,12000,[],[0 12000]);
verifyEmpty(testCase,failure)
verifyGreaterThan(testCase,delivery.p95_abs_sec,.015)
verifyLessThan(testCase,delivery.validation_p95_sec,1e-10)
% A clock jump at a turn cannot be explained by the frozen predictions.
after.delay_sec(1:20) = after.delay_sec(1:20)+.035;
[~,~,failure] = verify_physiology_alignment(w,after,new,12000,[],[0 12000]);
verifyNotEmpty(testCase,failure)
end

function testHoldoutExcludesOwnBlock(testCase)
[f,w,b] = example();
b.bias_sec(1) = b.bias_sec(1)+.003;
new = refit_ecg_positions(f,w,b);
verifyEqual(testCase,new.ecg_position.windows.withheld_bias_sec(1),.006,'AbsTol',1e-8)
verifyEqual(testCase,new.ecg_position.windows.expected_sec(1),.006,'AbsTol',1e-8)
end

function testInsufficientEvidenceDoesNotRefit(testCase)
[f,w,b] = example();
verifyEmpty(testCase,refit_ecg_positions(f,w,b(1:2,:)))
a = b;
a.episode(:) = 1;
verifyEmpty(testCase,refit_ecg_positions(f,w,a))
f.reference = "Mastoid";
verifyEmpty(testCase,refit_ecg_positions(f,w,b))
end

function testReproducibleSmallOrConstantBiasRefits(testCase)
for variation = [0 .001 .004]
    [f,w,b,clock] = example();
    b.bias_sec = .009+variation*(b.code==3);
    code = f.ecg_position.windows.code;
    w.delay_sec = physiology_delay(clock,w.time_sec)+.009+variation*(code==3);
    f = fit_physiology_alignment(w,12000,[],[0 12000],clock.zones);
    f.ecg_position = ecg_position_report(w,f,code,ceil(w.time_sec/600),60);
    [new,est] = refit_ecg_positions(f,w,b);
    assertNotEmpty(testCase,new)
    verifyEqual(testCase,est.bias_ms,[9+1000*variation;9],'AbsTol',1e-9)
    verifyEqual(testCase,new.offset_sec,clock.offset_sec,'AbsTol',1e-10)
    verifyEqual(testCase,new.drift_sec_per_sec,clock.drift_sec_per_sec,'AbsTol',1e-10)
    verifyEqual(testCase,new.zones,clock.zones)
end
end

function testChangingOrUnsupportedWindowsGetNoBias(testCase)
[f,w,b] = example();
f.ecg_position.windows.code(40) = NaN;
new = refit_ecg_positions(f,w,b);
assertNotEmpty(testCase,new)
verifyEqual(testCase,expected_ecg_bias(new,w(40,:)),0)
verifyEqual(testCase,new.accepted_counts(new.pair_names=="ECG"),height(w)-1)
end

function testRepeatedSinglePositionOnLeadingClock(testCase)
[~,w,b,clock] = example();
b.code(:) = 3;
b.bias_sec(:) = .011;
w.delay_sec = physiology_delay(clock,w.time_sec)+.011;
f = fit_physiology_alignment(w,12000,[],[0 12000],clock.zones);
f.trigger_mode = "leading";
f.ecg_position = ecg_position_report(w,f,3*ones(height(w),1),ceil(w.time_sec/600),60);
[new,est] = refit_ecg_positions(f,w,b);
assertNotEmpty(testCase,new)
verifyEqual(testCase,new.trigger_mode,"leading")
verifyEqual(testCase,new.offset_sec,clock.offset_sec,'AbsTol',1e-10)
verifyEqual(testCase,est.bias_ms,11,'AbsTol',1e-9)
verifyTrue(testCase,isnan(est.held_gain_ms))
verifyTrue(testCase,new.review_required)
end

function testOppositeEvidenceAndPolarity(testCase)
[f,w,b] = example();
other = b;
other.pair(:) = "EOG_M2";
other.bias_sec = -other.bias_sec;
verifyEmpty(testCase,refit_ecg_positions(f,w,[b;other]))
b.status(1) = "conflict";
verifyError(testCase,@() refit_ecg_positions(f,w,b),'fit_physiology_alignment:ECGPositionConflict')
b.status(:) = "conflict";
verifyError(testCase,@() refit_ecg_positions(f,w,b),'fit_physiology_alignment:ECGPositionConflict')
end

function testGapUsesOnlyStableNativeSamples(testCase)
p.candidate.segment = 1;
p.status = "review";
p.windows10 = table([10;20;30;40],repmat("ECG",4,1),'VariableNames',{'time_sec','pair'});
e = table(1,6,7,'VariableNames',{'segment','code','bias_ms'});
f.ecg_position.estimates = e;
s = table(1,60,'VariableNames',{'edf_start_sample','edf_duration_sec'});
edf = struct('trigger_Fs',1,'DC_trace',zeros(60,1));
meta = struct('signal_labels','Pos.','samples_in_record',1);
signals = {[6*ones(20,1);3*ones(15,1);6*ones(25,1)]};
z = label_gap_positions({p},f,s,edf,struct('data_record_duration',1),meta,signals);
verifyEqual(testCase,z{1}.windows10.position_bias_sec,[.007;0;0;.007])
end

function testChangingDerivationCannotCreatePositionEffect(testCase)
[f,w,b] = example();
a = b;
a.pair(a.code==3) = "EOG_M2";
verifyEmpty(testCase,refit_ecg_positions(f,w,a))
% Three simultaneous leads measuring eight centers still give eight.
b.windows(:) = 4;
a = b(1:4,:);
c = a;
c.pair(:) = "EOG_M2";
d = a;
d.pair(:) = "EOG_bipolar";
verifyEmpty(testCase,refit_ecg_positions(f,w,[a;c;d]))
end

function testRecheckFastDriftBoundaries(testCase)
[f,w,b] = example();
f.boundary_errors_sec = [.010;.012];
f.boundary_times_sec = f.zones(1:2)';
new = refit_ecg_positions(f,w,b);
verifyEqual(testCase,new.boundary_errors_sec,[-.001;.001],'AbsTol',1e-10)
f.boundary_errors_sec(2) = -.009;
verifyError(testCase,@() refit_ecg_positions(f,w,b),'fit_physiology_alignment:LocalDisagreement')
end

function testECGEdgeUsesStablePositionOnBothKnots(testCase)
[f,w,b] = example();
f.boundary_errors_sec = [-.005;-.005];
f.boundary_times_sec = [0;300];
f.ecg_probes = struct('probe',1,'segment',1,'era',1,'code',3,'bias_sec',0,'knots',1:2);
new = refit_ecg_positions(f,w,b);
verifyEqual(testCase,new.boundary_errors_sec,[0;0],'AbsTol',1e-10)
verifyEqual(testCase,ecg_drift_bias(new,1),.016,'AbsTol',1e-10)
end

function testSeparateInteriorAndNestedTerminalExpectations(testCase)
[f,w,b] = example();
f.boundary_times_sec = [4200;7200;10800;11100;11700;12000];
f.boundary_errors_sec = [.005;.005;-.005;-.005;-.005;-.005];
f.ecg_probes = struct('probe',{2,0},'segment',1,'era',1,'code',{6,3}, ...
    'bias_sec',0,'knots',{1:2,3:6});
new = refit_ecg_positions(f,w,b);
verifyEqual(testCase,new.boundary_errors_sec,zeros(6,1),'AbsTol',1e-10)
verifyEqual(testCase,ecg_drift_bias(new,2),.006,'AbsTol',1e-10)
verifyEqual(testCase,ecg_drift_bias(new,0),.016,'AbsTol',1e-10)
verifyEqual(testCase,ecg_drift_bias(new,1),0)
f.ecg_probes(2).era = 2;
verifyError(testCase,@() refit_ecg_positions(f,w,b),'fit_physiology_alignment:LocalDisagreement')
end

function testSegmentHoldoutUsesCorrectedRows(testCase)
[~,w,b,clock] = example();
w.segment(81:90) = 2;
f = fit_physiology_alignment(w,12000,[],[0 12000],clock.zones);
ep = ceil(w.time_sec/600);
f.ecg_position = ecg_position_report(w,f,3+3*mod(ep,2),ep,[60 60]);
b.segment(9) = 2;
new = refit_ecg_positions(f,w,b);
assertNotEmpty(testCase,new)
verifyEqual(testCase,new.offset_sec,clock.offset_sec,'AbsTol',1e-10)
end

function testRestartRefitKeepsOnlyPreviouslyVerifiedSteps(testCase)
for step = [0 .067 -.084]
    [~,w,b,clock] = example();
    r = table(1,1,5980,6020,5980,6020,'VariableNames', ...
        {'before_segment','after_segment','flat_start_sec','flat_end_sec','gap_start_sec','gap_end_sec'});
    ep = ceil(w.time_sec/600);
    state = 3+3*mod(ep,2);
    b.era = 1+double(b.start_sec>6000);
    clock.zones = [2400 4200 .007];
    w.delay_sec = physiology_delay(clock,w.time_sec)+.006+.010*(state==3)+step*(w.time_sec>6000);
    f = fit_physiology_alignment(w,12000,[],[0 12000],clock.zones,r);
    f.ecg_position = ecg_position_report(w,f,state,ep,60);
    verifyEmpty(testCase,refit_ecg_positions(f,w,b))
    % A small offset error after the restart must not create a new step.
    f.restarts.shift_sec = step+.001*sign(step);
    f.restart_checks = verify_edf_restarts(w,f);
    [new,est] = refit_ecg_positions(f,w,b);
    assertNotEmpty(testCase,new)
    verifyEqual(testCase,new.restarts.shift_sec,f.restarts.shift_sec)
    verifyEqual(testCase,new.zones,clock.zones)
    verifyEqual(testCase,est.era,[1;1;2;2])
    verifyEqual(testCase,new.restart_checks.status,"verified")
    local = new.local_holdout_p95_sec(new.pair_names=="ECG",:);
    verifySize(testCase,local,[1 6])
    verifyLessThan(testCase,max(local),.002)
    after = w;
    after.delay_sec = w.delay_sec-physiology_delay(new,w.time_sec);
    [~,issue] = verify_edf_restarts(w,new,after);
    verifyEmpty(testCase,issue)
    sparse = after;
    lost = find(state==3 & w.time_sec>6000,11);
    sparse.status(lost) = "weak";
    [~,~,issue] = verify_physiology_alignment(w,sparse,new,12000,[],[0 12000]);
    verifyEqual(testCase,issue.identifier,'verify_physiology_alignment:ECGPosition')
    after.delay_sec(w.time_sec>6000) = after.delay_sec(w.time_sec>6000)+.030;
    [~,issue] = verify_edf_restarts(w,new,after);
    verifyNotEmpty(testCase,issue)
    % A single recurring code in the other era cannot calibrate this side.
    verifyEmpty(testCase,refit_ecg_positions(f,w,b(b.era==1,:)))
end
end
