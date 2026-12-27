function tests = test_plot_recording_physiology
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
testCase.addTeardown(@set,groot,'defaultFigureVisible',get(groot,'defaultFigureVisible'))
set(groot,'defaultFigureVisible','off')
end

function testGlobalTimeKeepsGapsAndShowsDeliveredDelays(testCase)
[windows,timing,segments] = example_data();
after = windows;
after.delay_sec = [0.003; 0.7; -0.001; 0.8];
after.status(4) = "unconfirmed";
h = plot_recording_physiology(windows,timing,segments,after,[]);
testCase.addTeardown(@delete,h)
fit = findall(h,'Type','line','DisplayName','Recording-wide fit');
verifyEqual(testCase,fit.XData,[0 2])
verifyEqual(testCase,fit.YData,[500 572],'AbsTol',1e-10)
residual = findall(h,'Tag','recording_residual');
ecg = findall(residual,'DisplayName','ECG II');
verifyEqual(testCase,ecg.XData,[0.25 1.5 1.75])
verifyEqual(testCase,ecg.YData,[1 -2 2],'AbsTol',1e-10)
delivered = findall(h,'Tag','recording_delivered');
confirmed = findall(delivered,'DisplayName','ECG II');
verifyEqual(testCase,confirmed.XData,[0.25 1.5])
verifyEqual(testCase,confirmed.YData,[3 -1],'AbsTol',1e-10)
coverage = findall(h,'Tag','recording_coverage');
verifyEqual(testCase,coverage.XLim,[0 2])
strips = findall(coverage,'Tag','segment_strip');
verifyNumElements(testCase,strips,3)
colors = vertcat(strips.FaceColor);
verifyEqual(testCase,colors(1,:),colors(3,:))
verifyNotEqual(testCase,colors(1,:),colors(2,:))
boundaries = findall(coverage,'Tag','segment_boundary');
verifyEqual(testCase,sort([boundaries.Value]),[0.5 0.625 0.75 1])
xlim(delivered,[0.5 1.75])
verifyEqual(testCase,residual.XLim,[0.5 1.75])
end

function testPooledRoleIsSeparateFromOrdinaryWindowCount(testCase)
[w,fit,segments] = example_data();
fit.review_required = false;
fit.pool.support = "Mastoid";
h = plot_recording_physiology(w,fit,segments,w,[]);
testCase.addTeardown(@delete,h)
coverage = findall(h,'Tag','recording_coverage');
labels = string(coverage.YTickLabel);
verifyTrue(testCase,any(contains(labels,'0/0') & contains(labels,'pooled support')))
end

function testECGAdjustmentDisplaysActualClockAndSource(testCase)
[w,fit,segments] = example_data();
fit.ecg_calibration = struct('original_ms',500,'source',"Mastoid",'adjustment_ms',-8,'blocks',20);
fit.offset_sec = .492;
h = plot_recording_physiology(w,fit,segments,w,[]);
testCase.addTeardown(@delete,h)
layout = findall(h,'Type','tiledlayout');
heading = string(layout.Title.String);
verifyTrue(testCase,any(contains(heading,"Mastoid adjustment -8.00 ms")))
curve = findall(h,'Type','line','DisplayName','Recording-wide fit');
verifyEqual(testCase,curve.YData,[492 564],'AbsTol',1e-10)
end

function testPositionPredictionsAreValidationOnly(testCase)
[w,fit,segments] = example_data();
fit.ecg_calibration = struct('original_ms',500,'source',"Mastoid",'adjustment_ms',-8,'blocks',20);
fit.offset_sec = .492;
fit.ecg_position = position_data();
after = w;
after.delay_sec = [.010;1;.005;.009];
h = plot_recording_physiology(w,fit,segments,after,[]);
testCase.addTeardown(@delete,h)
ax = findall(h,'Tag','recording_ecg_position');
verifyTrue(testCase,contains(string(ax.Title.String),'Validation only'))
verifyTrue(testCase,contains(string(ax.Title.String),'-2.49 ms'))
observed = findall(ax,'DisplayName','Position 4');
verifyEqual(testCase,observed.XData,[.25 1.75])
verifyEqual(testCase,observed.YData,[9 10],'AbsTol',1e-10)
verifyEqual(testCase,observed.LineStyle,'none')
expected = findall(ax,'DisplayName','Expected ECG bias');
verifyEqual(testCase,expected.XData,[.25 1.75])
verifyEqual(testCase,expected.YData,[10 9],'AbsTol',1e-10)
verifyEqual(testCase,expected.LineStyle,'none')
unknown = findall(ax,'DisplayName','Unknown or changing');
verifyEqual(testCase,unknown.YData,6,'AbsTol',1e-10)
% No position-specific steps enter the clock or the raw measurements.
curve = findall(h,'DisplayName','Recording-wide fit');
verifyEqual(testCase,curve.YData,[492 564],'AbsTol',1e-10)
raw = findall(findall(h,'Tag','recording_residual'),'DisplayName','ECG II');
verifyEqual(testCase,raw.YData,[9 6 10],'AbsTol',1e-10)
delivered = findall(findall(h,'Tag','recording_delivered'),'DisplayName','ECG II');
verifyEqual(testCase,delivered.YData,[10 5 9],'AbsTol',1e-10)
xlim(ax,[.25 1.5])
delay = findall(h,'Tag','recording_delay');
verifyEqual(testCase,delay.XLim,[.25 1.5])
verifyEmpty(testCase,findall(h,'Tag','recording_ecg_comparison'))
end

function testScalpReferenceShowsRawAndDiagnosticScores(testCase)
[w,fit,segments] = example_data();
fit.reference = "Mastoid";
fit.ecg_position = position_data();
fit.ecg_position.active = false;
fit.ecg_position.windows.residual_sec = [.009;-.002;.010];
fit.ecg_diagnostic.windows = fit.ecg_position.windows;
w.delay_sec([1 4]) = w.delay_sec([1 4])+.008;
h = plot_recording_physiology(w,fit,segments,[],[]);
testCase.addTeardown(@delete,h)
ax = findall(h,'Tag','recording_ecg_comparison');
verifyTrue(testCase,contains(string(ax.Title.String),'Diagnostic only'))
verifyTrue(testCase,contains(string(ax.Title.String),'2/3 windows'))
verifyTrue(testCase,contains(string(ax.Title.String),'10.00 to 2.00 ms'))
raw = findall(ax,'DisplayName','Raw ECG');
verifyEqual(testCase,raw.YData,[9 10],'AbsTol',1e-10)
corrected = findall(ax,'DisplayName','Bias-corrected ECG');
verifyEqual(testCase,corrected.XData,[.25 1.75])
verifyEqual(testCase,corrected.YData,[-1 1],'AbsTol',1e-10)
verifyEqual(testCase,corrected.LineStyle,'none')
unsupported = findall(ax,'DisplayName','Raw only (no prediction)');
verifyEqual(testCase,unsupported.YData,-2,'AbsTol',1e-10)
original = findall(findall(h,'Tag','recording_residual'),'DisplayName','ECG II');
verifyEqual(testCase,original.YData,[9 -2 10],'AbsTol',1e-10)
end

function testScalpValidationUsesConfirmedECGAndFrozenBias(testCase)
[w,fit,segments] = example_data();
fit.reference = "EOG_M2";
fit.ecg_position = position_data();
fit.ecg_position.active = false;
fit.secondary_ecg.windows = fit.ecg_position.windows;
% Shuffle delivery rows and include unrelated observations at the same time.
after = w([4 3 1 4 4],:);
after.status(1) = "unconfirmed";
after.segment(4) = 1;
after.pair(5) = "EOG_M2";
after.delay_sec = [.011;.004;.012;.015;.020];
h = plot_recording_physiology(w,fit,segments,after,[]);
testCase.addTeardown(@delete,h)
ax = findall(h,'Tag','recording_ecg_comparison');
verifyTrue(testCase,contains(string(ax.Title.String),'after resampling'))
verifyTrue(testCase,contains(string(ax.Title.String),'Used for validation'))
verifyTrue(testCase,contains(string(ax.Title.String),'1/2 windows'))
verifyTrue(testCase,contains(string(ax.Title.String),'12.00 to 4.00 ms'))
corrected = findall(ax,'DisplayName','Bias-corrected ECG');
verifyEqual(testCase,corrected.XData,.25)
verifyEqual(testCase,corrected.YData,2,'AbsTol',1e-10)
unsupported = findall(ax,'DisplayName','Raw only (no prediction)');
verifyEqual(testCase,unsupported.XData,1.5)
verifyEqual(testCase,unsupported.YData,4,'AbsTol',1e-10)
end

function testPositionDiagnosticWithoutCalibration(testCase)
[w,fit,segments] = example_data();
fit.ecg_position = position_data();
fit.ecg_position.active = false;
fit.ecg_position.drift_difference_sec = NaN;
fit.ecg_position.windows.code(2) = 0;
h = plot_recording_physiology(w,fit,segments,[],[]);
testCase.addTeardown(@delete,h)
ax = findall(h,'Tag','recording_ecg_position');
verifyTrue(testCase,contains(string(ax.Title.String),'Diagnostic only'))
verifyTrue(testCase,contains(string(ax.Title.String),'unavailable'))
verifyEmpty(testCase,findall(ax,'DisplayName','Expected ECG bias'))
zero = findall(ax,'DisplayName','Position 0');
verifyEqual(testCase,zero.YData,-2,'AbsTol',1e-10)
fit.ecg_position.windows.code(:) = NaN;
h = plot_recording_physiology(w,fit,segments,[],[]);
testCase.addTeardown(@delete,h)
verifyEmpty(testCase,findall(h,'Tag','recording_ecg_position'))
end

function info = position_data()
info.active = true;
info.drift_difference_sec = -.00249;
info.windows = table([900;5400;6300],[1;3;3],[4;NaN;4],[1;NaN;2], ...
    [.001;-.002;.002],[.010;NaN;.009],'VariableNames', ...
    {'time_sec','segment','code','episode','residual_sec','expected_sec'});
end

function testUnstableECGWarningKeepsMeasuredPeaks(testCase)
[w,fit,segments] = example_data();
w.pair(1) = "Mastoid";
fit.reference = "Mastoid";
fit.support = "Mastoid";
checks = table(true(3,1),'VariableNames',{'supported'});
h = plot_recording_physiology(w,fit,segments,w,[],checks);
testCase.addTeardown(@delete,h)
layout = findall(h,'Type','tiledlayout');
heading = string(layout.Title.String);
verifyTrue(testCase,any(contains(heading,"Unstable ECG polarity") & contains(heading,"3 disputed times")))
ax = findall(h,'Tag','recording_residual');
verifyNotEmpty(testCase,findall(ax,'DisplayName','ECG II'))
end

function testUsableLimitsAndNoDeliveryPanel(testCase)
[windows,timing,segments] = example_data();
segments.usable_start_sec = [180; 0; 0];
segments.usable_end_sec = [1800; 450; 2160];
timing.usable_sec = [180 5760];
h = plot_recording_physiology(windows(1:3,:),timing,segments,[],[]);
testCase.addTeardown(@delete,h)
ax = findall(h,'Tag','recording_delay');
verifyEqual(testCase,ax.XLim,[0 2])
fit = findall(ax,'DisplayName','Recording-wide fit');
verifyEqual(testCase,fit.XData,[0.05 1.6],'AbsTol',1e-10)
projection = findall(ax,'DisplayName','Extrapolated outside checks');
verifyEqual(testCase,projection.XData([1 2 4 5]),[0 0.05 1.6 2],'AbsTol',1e-10)
verifyTrue(testCase,isnan(projection.XData(3)))
cuts = findall(ax,'Tag','usable_limit');
verifyEqual(testCase,sort([cuts.Value]),fit.XData)
verifyEmpty(testCase,findall(h,'Tag','recording_delivered'))
end

function testMastoidReferenceCoverageAndRoles(testCase)
[w,fit,segments] = example_data();
w.pair = ["Mastoid";"EOG_bipolar";"EOG_M2";"ECG"];
w.masked = [true;true;false;false];
w.retained_fraction = [.82;.35;1;1];
fit.reference = "Mastoid";
fit.support = ["Mastoid","ECG"];
fit.corroboration = table(["ECG";"EOG_M2";"EOG_bipolar";"Mastoid"], ...
    ["ECG bias";"partial support";"unused";"reference"],'VariableNames',{'pair','role'});
confirmed = w;
confirmed.delay_sec = [.003;1;-.002;.001];
h = plot_recording_physiology(w,fit,segments,confirmed,[]);
testCase.addTeardown(@delete,h)
layout = findall(h,'Type','tiledlayout');
verifyTrue(testCase,any(contains(string(layout.Title.String),'Reference Mastoid')))
coverage = findall(h,'Tag','recording_coverage');
verifyEqual(testCase,coverage.YTick,0:4)
labels = string(coverage.YTickLabel);
verifyTrue(testCase,contains(labels(2),'partial support'))
verifyTrue(testCase,contains(labels(4),'ECG bias'))
verifyTrue(testCase,contains(labels(5),'Mastoid') && contains(labels(5),'reference'))
verifyTrue(testCase,any(contains(string(coverage.Title.String),'82%')))
masked = findall(coverage,'Tag','masked_window');
verifyEqual(testCase,masked.XData,900/3600)
verifyEqual(testCase,masked.YData,4)
for tag = ["recording_delay","recording_residual","recording_delivered"]
    ax = findall(h,'Tag',tag);
    line = findall(ax,'DisplayName','Mastoid (M1 - M2)');
    verifyEqual(testCase,line.XData,900/3600)
    verifyEqual(testCase,line.Color,masked.Color)
end
verifyEqual(testCase,line.YData,3,'AbsTol',1e-10)
end

function testReviewFlagSeparateFromRejection(testCase)
[w,fit,segments] = example_data();
fit.support = ["ECG","EOG_bipolar"];
fit.review_required = true;
fit.review_reason = "Check a second comparison";
h = plot_recording_physiology(w,fit,segments,[],[]);
testCase.addTeardown(@delete,h)
layout = findall(h,'Type','tiledlayout');
heading = string(layout.Title.String);
verifyTrue(testCase,any(contains(heading,'REVIEW REQUIRED')))
verifyTrue(testCase,any(contains(heading,fit.review_reason)))
verifyFalse(testCase,any(contains(heading,'REJECTED')))
coverage = findall(h,'Tag','recording_coverage');
labels = string(coverage.YTickLabel);
verifyTrue(testCase,contains(labels(3),'agreeing fit'))
verifyTrue(testCase,contains(labels(4),'reference'))
end

function testLeadingFailurePreservesLastMeasuredTrigger(testCase)
[windows,~,segments] = example_data();
segments = segments(1,:);
segments.last_pair_sec = 960;
failure = MException('example:FitRejected','Insufficient physiological evidence.');
h = plot_recording_physiology(windows([],:),[],segments,[],failure);
testCase.addTeardown(@delete,h)
layout = findall(h,'Type','tiledlayout');
verifyTrue(testCase,any(contains(string(layout.Title.String),'REJECTED')))
verifyTrue(testCase,any(contains(string(layout.Title.String),failure.message)))
verifyEmpty(testCase,findall(h,'Tag','recording_residual'))
delay = findall(h,'Tag','recording_delay');
verifyEqual(testCase,delay.XLim,[0 30])
last = findall(delay,'Tag','last_pair');
verifyEqual(testCase,last.Value,16)
end

function testRestartBreaksFitAtTriggerGapAndMarksActualFlatline(testCase)
[windows,timing,segments] = example_data();
timing.restarts = table([1;2],[2;3],[1710;2640],[2230;3580],[1800;2700], ...
    [2250;3600],[-.055;.025],'VariableNames',{'before_segment','after_segment', ...
    'flat_start_sec','flat_end_sec','gap_start_sec','gap_end_sec','shift_sec'});
timing.zones = [450 720 .010];
h = plot_recording_physiology(windows,timing,segments,windows,[]);
testCase.addTeardown(@delete,h)
fit = findall(h,'Type','line','DisplayName','Recording-wide fit');
verifyEqual(testCase,fit.XData,[0 450 720 1800 NaN 2250 2700 NaN 3600 7200]/3600)
verifyEqual(testCase,fit.YData,[500 504.5 517.2 528 NaN 477.5 482 NaN 516 552],'AbsTol',1e-9)
for ax = findall(h,'Type','axes')'
    limits = findall(ax,'Tag','edf_flatline_limit');
    verifyEqual(testCase,sort([limits.Value]),[1710 2230 2640 3580]/3600)
end
layout = findall(h,'Type','tiledlayout');
verifyTrue(testCase,any(contains(string(layout.Title.String),'-55.00 ms')))
verifyTrue(testCase,any(contains(string(layout.Title.String),'+25.00 ms')))
end

function testRestartBreaksExtrapolationAndPreservesRejection(testCase)
[windows,timing,segments] = example_data();
timing.restarts = table(1,2,1720,2220,1800,2250,-.05,'VariableNames', ...
    {'before_segment','after_segment','flat_start_sec','flat_end_sec', ...
    'gap_start_sec','gap_end_sec','shift_sec'});
timing.usable_sec = [2400 6500];
failure = MException('example:Unconfirmed','Unconfirmed offset.');
h = plot_recording_physiology(windows,timing,segments,[],failure);
testCase.addTeardown(@delete,h)
projection = findall(h,'DisplayName','Extrapolated outside checks');
verifyEqual(testCase,projection.XData,[0 1800 NaN 2250 2400 NaN 6500 7200]/3600)
fit = findall(h,'Type','line','DisplayName','Recording-wide fit');
verifyEqual(testCase,fit.XData,[2400 6500]/3600)
layout = findall(h,'Type','tiledlayout');
verifyTrue(testCase,any(contains(string(layout.Title.String),failure.message)))
end

function testClinicalGapBreaksCoverageWithinOneTriggerSegment(testCase)
[windows,timing,segments] = example_data();
windows.segment(:) = 1;
segments = segments(1,:);
segments.edf_duration_sec = 7200;
segments.last_pair_sec = 7200;
timing.restarts = table(1,1,4200,4215.25,4200,4215.25,.974,'VariableNames', ...
    {'before_segment','after_segment','flat_start_sec','flat_end_sec', ...
    'gap_start_sec','gap_end_sec','shift_sec'});
h = plot_recording_physiology(windows,timing,segments,windows,[]);
testCase.addTeardown(@delete,h)
fit = findall(h,'DisplayName','Recording-wide fit');
verifyEqual(testCase,fit.XData,[0 4200 NaN 4215.25 7200]/3600)
verifyEmpty(testCase,findall(h,'Tag','segment_boundary'))
coverage = findall(h,'Tag','recording_coverage');
strips = findall(coverage,'Tag','segment_strip');
verifyNumElements(testCase,strips,2)
left = arrayfun(@(p)min(p.XData),strips);
right = arrayfun(@(p)max(p.XData),strips);
verifyEqual(testCase,sortrows([left(:) right(:)]),[0 4200;4215.25 7200]/3600)
layout = findall(h,'Type','tiledlayout');
verifyTrue(testCase,any(contains(string(layout.Title.String),'Within segment 1')))
verifyTrue(testCase,any(contains(string(layout.Title.String),'15.25 s')))
end

function [windows,timing,segments] = example_data()
segments = table([0;2250;3600],[1800;450;3600],[1800;450;3600], ...
    'VariableNames',{'start_sec','edf_duration_sec','last_pair_sec'});
windows = table([1;2;3;3],[900;2400;5400;6300],repmat("ECG",4,1), ...
    [0.510;1.6;0.552;0.565],["accepted";"weak";"accepted";"accepted"], ...
    'VariableNames',{'segment','time_sec','pair','delay_sec','status'});
timing = struct('reference',"ECG",'offset_sec',0.5,'drift_sec_per_sec',1e-5, ...
    'usable_sec',[0 7200]);
end
