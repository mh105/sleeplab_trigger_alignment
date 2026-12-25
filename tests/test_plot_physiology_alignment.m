function tests = test_plot_physiology_alignment
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
project_path = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(project_path, 'helper_functions'))
visibility = get(groot, 'defaultFigureVisible');
testCase.addTeardown(@set, groot, 'defaultFigureVisible', visibility)
set(groot, 'defaultFigureVisible', 'off')
end

function testFullSegmentModelAndResiduals(testCase)
windows = example_windows();
timing = struct('reference', "ECG", 'offset_sec', -0.30, ...
    'drift_sec_per_sec', 0.036/7200);
h = plot_physiology_alignment(windows, timing, 7200, 2);
testCase.addTeardown(@delete, h)
fit = findall(h, 'Type', 'line', 'DisplayName', 'Selected fit');
verifyEqual(testCase, fit.XData, [0 2])
verifyEqual(testCase, fit.YData, [-300 -264], 'AbsTol', 1e-10)
residual = findall(h, 'Tag', 'physiology_residual');
ecg = findall(residual, 'Type', 'line', 'DisplayName', 'ECG II');
verifyEqual(testCase, ecg.XData, [0.5 1.5])
verifyEqual(testCase, ecg.YData, [1 -2], 'AbsTol', 1e-10)
coverage = findall(h, 'Tag', 'physiology_coverage');
verifyEqual(testCase, coverage.XLim, [0 2])
verifyTrue(testCase, contains(string(coverage.YTickLabel(1,:)), '1/2'))
verifyEmpty(testCase, findall(h, 'Tag', 'trigger_residual'))
end

function testResidualsUseSignedMillisecondsAndSharedTimeAxis(testCase)
timing = struct('reference', "ECG", 'offset_sec', -0.30, ...
    'drift_sec_per_sec', 0.036/7200);
triggers = table([0;900;7200], [-0.005;0.002;0.003], ...
    'VariableNames', {'time_sec','residual_sec'});
h = plot_physiology_alignment(example_windows(), timing, 7200, 1, triggers);
testCase.addTeardown(@delete, h)
trigger = findall(h, 'Tag', 'trigger_residual');
pulses = findall(trigger, 'Type', 'line');
verifyEqual(testCase, pulses.XData, [0 0.25 2])
verifyEqual(testCase, pulses.YData, [-5 2 3], 'AbsTol', 1e-10)
residual = findall(h, 'Tag', 'physiology_residual');
verifyEqual(testCase, residual.XLim, trigger.XLim)
xlim(trigger, [0.1 1])
verifyEqual(testCase, residual.XLim, [0.1 1])
end

function testRestartWithinSecondSegmentUsesLocalTimes(testCase)
timing = struct('reference',"ECG",'offset_sec',-.30,'drift_sec_per_sec',0);
timing.restarts = table([1;2],[2;2],[5390;10800],[7195;10815.25], ...
    [5400;10800],[7200;10815.25],[-.05;.982],'VariableNames', ...
    {'before_segment','after_segment','flat_start_sec','flat_end_sec', ...
     'gap_start_sec','gap_end_sec','shift_sec'});
clock.start_sec = [0;7200];
local = segment_physiology_timing(timing,clock,[0 5400;0 7200]);
triggers = table([0;3595;3625;7200],[.001;0;-.002;0], ...
    'VariableNames',{'time_sec','residual_sec'});
windows = example_windows();
windows.delay_sec(windows.pair=="ECG") = [-.349;.630];
h = plot_physiology_alignment(windows,local(2),7200,2,triggers);
testCase.addTeardown(@delete,h)
fit = findall(h,'DisplayName','Selected fit');
verifyEqual(testCase,fit.XData,[0 3600 NaN 3615.25 7200]/3600)
verifyEqual(testCase,fit.YData,[-350 -350 NaN 632 632],'AbsTol',1e-9)
ax = findall(h,'Tag','physiology_residual');
ecg = findall(ax,'DisplayName','ECG II');
verifyEqual(testCase,ecg.YData,[1 -2],'AbsTol',1e-9)
for ax = findall(h,'Type','axes')'
    edges = findall(ax,'Tag','edf_flatline_limit');
    verifyEqual(testCase,sort([edges.Value]),[3600 3615.25]/3600)
end
layout = findall(h,'Type','tiledlayout');
verifyTrue(testCase,any(contains(string(layout.Title.String),'+982.00 ms')))
end

function testShowOnlyFittedPortionAlongsideCompleteTriggerResiduals(testCase)
timing = struct('reference',"ECG",'offset_sec',-0.30,'drift_sec_per_sec',0.036/7200);
triggers = table([0;900;7200],[-0.005;0.002;0.003], ...
    'VariableNames',{'time_sec','residual_sec'});
windows = example_windows();
h = plot_physiology_alignment(windows(1:3,:),timing,7200,1,triggers,[900 3600]);
testCase.addTeardown(@delete,h)
fit = findall(h,'Type','line','DisplayName','Selected fit');
verifyEqual(testCase,fit.XData,[0.25 1])
verifyEqual(testCase,fit.YData,[-295.5 -282],'AbsTol',1e-10)
trigger = findall(h,'Tag','trigger_residual');
verifyEqual(testCase,trigger.XLim,[0 2])
end

function testRejectedSegmentShowsEvidenceWithoutFit(testCase)
triggers = table([0;7200], [0;0], 'VariableNames', {'time_sec','residual_sec'});
h = plot_physiology_alignment(example_windows(), [], 7200, 1, triggers);
testCase.addTeardown(@delete, h)
verifyEmpty(testCase, findall(h, 'Tag', 'physiology_residual'))
verifyNotEmpty(testCase, findall(h, 'Tag', 'trigger_residual'))
verifyEmpty(testCase, findall(h, 'DisplayName', 'Selected fit'))
delay = findall(h, 'Tag', 'physiology_delay');
verifyEqual(testCase, delay.XLim, [0 2])
eye = findall(delay, 'Type', 'line', 'DisplayName', 'EOG (E1 - M2)');
verifyEqual(testCase, eye.YData, -292, 'AbsTol', 1e-10)
verifyLessThan(testCase, delay.YLim(2), 0)
end

function testProjectedSegmentKeepsCommonFit(testCase)
timing = struct('reference',"ECG",'offset_sec',0.30,'drift_sec_per_sec',8e-6);
h = plot_physiology_alignment([],timing,848,1);
testCase.addTeardown(@delete,h)
layout = findall(h,'Type','tiledlayout');
verifyTrue(testCase,contains(layout.Title.String,'projected'))
verifyNotEmpty(testCase,findall(h,'DisplayName','Selected fit'))
end

function testMastoidStepsMaskedCoverageAndCommonResidual(testCase)
w = example_windows();
w.pair(w.pair=="ECG") = "Mastoid";
w.masked = w.pair=="Mastoid";
timing = struct('reference',"Mastoid",'offset_sec',-0.30,'drift_sec_per_sec',0.036/7200);
triggers = table([0;1500],[0;0.004],'VariableNames',{'time_sec','residual_sec'});
checks = table("Mastoid",3000,4200,.004,false,'VariableNames', ...
    {'pair','before_sec','after_sec','step_sec','is_failure'});
h = plot_physiology_alignment(w,timing,7200,1,triggers,[0 6400],checks);
testCase.addTeardown(@delete,h)
layout = findall(h,'Type','tiledlayout');
heading = string(layout.Title.String);
verifyTrue(testCase,any(contains(heading,'Reference Mastoid')))
verifyTrue(testCase,any(contains(heading,'LEADING') & contains(heading,'QC')))
steps = findall(h,'Tag','physiology_steps');
point = findall(steps,'DisplayName','Mastoid (M1 - M2)');
verifyEqual(testCase,point.YData,4)
residual = findall(h,'Tag','physiology_residual');
line = findall(residual,'DisplayName','Mastoid (M1 - M2)');
verifyEqual(testCase,line.YData,[1 -2],'AbsTol',1e-10)
verifyEqual(testCase,line.Color,point.Color)
coverage = findall(h,'Tag','physiology_coverage');
verifyEqual(testCase,coverage.YTick,1:4)
circles = findall(coverage,'Tag','masked_window');
verifyEqual(testCase,circles.XData,[0.5 1.5])
verifyEqual(testCase,circles.YData,[4 4])
verifyTrue(testCase,any(contains(string(coverage.Title.String),'2 accepted')))
end

function testLeadingRejectionShowsBracketAndObservedPulsesOnly(testCase)
triggers = table([0;1500],[0;0.004], ...
    'VariableNames',{'time_sec','residual_sec'});
checks = table("ECG",3000,4200,-0.620,true,'VariableNames', ...
    {'pair','before_sec','after_sec','step_sec','is_failure'});
h = plot_physiology_alignment(example_windows(),[],7200,1,triggers,[0 7200],checks);
testCase.addTeardown(@delete,h)
steps = findall(h,'Tag','physiology_steps');
verifyEqual(testCase,steps.XLim,[0 2])
point = findall(steps,'Type','line');
verifyEqual(testCase,point.YData,-620)
verifyEqual(testCase,point.XData,1)
ax = findall(h,'Tag','trigger_residual');
pulses = findall(ax,'Type','line');
verifyEqual(testCase,pulses.XData,[0 1500]/3600)
verifyEmpty(testCase,findall(h,'DisplayName','Selected fit'))
end

function testShortSegmentOrAllWindowsRejected(testCase)
windows = example_windows();
windows.status(:) = "weak";
triggers = table();
for duration_sec = [7200 45]
    if duration_sec < 60
        windows = windows([],:);
        triggers = table([0;45], [0;0], 'VariableNames', {'time_sec','residual_sec'});
    end
    h = plot_physiology_alignment(windows, [], duration_sec, 3, triggers);
    testCase.addTeardown(@delete, h)
    delay = findall(h, 'Tag', 'physiology_delay');
    verifyEmpty(testCase, findall(h, 'Type', 'legend'))
    trigger = findall(h, 'Tag', 'trigger_residual');
    if isempty(triggers)
        verifyEmpty(testCase, trigger)
    else
        verifyEqual(testCase, trigger.XLim, [0 0.75])
    end
    message = findobj(delay, 'Type', 'text');
    verifyTrue(testCase, contains(string(message.String), 'window'))
end
end

function windows = example_windows()
time_sec = repelem([1800; 5400], 3);
pair = repmat(["EOG_M2"; "EOG_bipolar"; "ECG"], 2, 1);
delay_sec = [-0.292; NaN; -0.290; 1.940; NaN; -0.275];
status = ["accepted"; "bad signal"; "accepted"; ...
    "ambiguous"; "unavailable"; "accepted"];
windows = table(time_sec, pair, delay_sec, status);
end
