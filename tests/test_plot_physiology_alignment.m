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
end

function testRejectedSegmentShowsEvidenceWithoutFit(testCase)
h = plot_physiology_alignment(example_windows(), [], 7200, 1);
testCase.addTeardown(@delete, h)
verifyEmpty(testCase, findall(h, 'Tag', 'physiology_residual'))
verifyEmpty(testCase, findall(h, 'DisplayName', 'Selected fit'))
delay = findall(h, 'Tag', 'physiology_delay');
verifyEqual(testCase, delay.XLim, [0 2])
eye = findall(delay, 'Type', 'line', 'DisplayName', 'EOG (E1 - M2)');
verifyEqual(testCase, eye.YData, -292, 'AbsTol', 1e-10)
verifyLessThan(testCase, delay.YLim(2), 0)
end

function testShortSegmentOrAllWindowsRejected(testCase)
windows = example_windows();
windows.status(:) = "weak";
for duration_sec = [7200 45]
    if duration_sec < 60
        windows = windows([],:);
    end
    h = plot_physiology_alignment(windows, [], duration_sec, 3);
    testCase.addTeardown(@delete, h)
    delay = findall(h, 'Tag', 'physiology_delay');
    verifyEmpty(testCase, findall(h, 'Type', 'legend'))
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
