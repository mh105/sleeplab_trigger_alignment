function tests = test_drift_position_context
tests = functiontests(localfunctions);
end

function setupOnce(~)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
end

function testNativeTimesAndSustainedChange(testCase)
[args,origin] = fixture();
context = drift_position_context(args{:});
verifyEqual(testCase,context.position_sec,(1.5:.5:341)'-origin)
verifyEqual(testCase,context.movement_sec,(2:2:340)'-origin)
verifyEqual(testCase,context.movement,(2:2:340)')
events = context.transitions;
assertEqual(testCase,height(events),1)
verifyEqual(testCase,events.time_sec,151-origin)
verifyEqual(testCase,[events.from_code events.to_code],[1 4])
verifyEqual(testCase,events.edf_r,1,'AbsTol',1e-12)
verifyLessThan(testCase,events.hd_r,.95)
verifyTrue(testCase,events.advisory)
% Swapping the two template banks preserves the warning.
[args{7}.edf,args{7}.hd] = deal(args{7}.hd,args{7}.edf);
context = drift_position_context(args{:});
verifyLessThan(testCase,context.transitions.edf_r,.95)
verifyTrue(testCase,context.transitions.advisory)
end

function testTemplatesExcludeTurnAndRequireSupport(testCase)
[args,origin] = fixture();
q = args{7}.time_sec;
args{7}.hd = args{7}.edf;
args{7}.hd(abs(q-(151-origin))<15,:) = -args{7}.edf(abs(q-(151-origin))<15,:);
context = drift_position_context(args{:});
verifyFalse(testCase,context.transitions.advisory)
% Nine post-turn beats remain after the 15 s guard. Beats from an older
% position run must not contribute to the comparison either.
args{7}.time_sec = (20:173)';
context = drift_position_context(args{:});
verifyEqual(testCase,context.transitions.n_after,9)
verifyEqual(testCase,context.transitions.n_before,nnz(q>=90-origin & q<149-origin-15))
verifyTrue(testCase,isnan(context.transitions.hd_r))
verifyFalse(testCase,context.transitions.advisory)
args{1}.candidate.center_sec = 339;
context = drift_position_context(args{:});
verifyEqual(testCase,context.transitions.n_before,0)
verifyFalse(testCase,context.transitions.advisory)
end

function testInvalidAndMissingChannels(testCase)
args = fixture();
args{5}(3) = args{5}(1);
context = drift_position_context(args{:});
verifyEmpty(testCase,context.position)
verifyEmpty(testCase,context.transitions)
verifyNotEmpty(testCase,context.movement)
args{5}(3) = [];
args{6}{1}(301) = NaN;
args{6}{2}(end) = [];
context = drift_position_context(args{:});
verifyNotEmpty(testCase,context.position)
verifyEmpty(testCase,context.transitions)
verifyEmpty(testCase,context.movement)
args{5}(1).samples_in_record = NaN;
args{5}(2).signal_labels = 'Other';
context = drift_position_context(args{:});
verifyEmpty(testCase,context.position_sec)
verifyEmpty(testCase,context.movement_sec)
end

function testNoAcceptedBeatsAndNoMotionVeto(testCase)
args = fixture();
args{7} = struct('time_sec',zeros(0,1),'edf',[],'hd',[]);
context = drift_position_context(args{:});
verifyFalse(testCase,context.transitions.advisory)
verifyTrue(testCase,isnan(context.transitions.edf_r))
args{6}{1}(:) = 4;
args{6}{2}(80) = 900;
context = drift_position_context(args{:});
verifyEmpty(testCase,context.transitions)
verifyEqual(testCase,max(context.movement),900)
end

function [args,origin] = fixture()
% 2 Hz position, 0.5 Hz movement, nonintegral origin on both clocks.
origin = 141/128;
segment = table(142,'VariableNames',{'edf_start_sample'});
edf = struct('trigger_Fs',128,'DC_trace',zeros(1,400*128));
header.data_record_duration = 2;
meta = struct('signal_labels',{'Pos.','Mvmt'},'samples_in_record',{4,1});
t = 0:.5:399.5;
position = ones(size(t));
position(t>=70 & t<90) = 3;   % transient flip back to the same state
position(t>=149) = 2;         % brief intermediate state during a turn
position(t>=151) = 4;
signals = {position,(0:2:398)'};
probe = struct('interval_sec',[0 340],'candidate',struct('center_sec',160));
shapes.time_sec = (20:300)';
shapes.edf = repmat([-1 2 -1],numel(shapes.time_sec),1);
shapes.hd = shapes.edf;
after = shapes.time_sec>151;
shapes.hd(after,:) = repmat([0 2 -2],nnz(after),1);
args = {probe,segment,edf,header,meta,signals,shapes};
end
