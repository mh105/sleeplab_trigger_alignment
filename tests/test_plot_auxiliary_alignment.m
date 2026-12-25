function tests = test_plot_auxiliary_alignment
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
testCase.addTeardown(@set,groot,'defaultFigureVisible',get(groot,'defaultFigureVisible'))
set(groot,'defaultFigureVisible','off')
end

function testClockJumpAndResidualsStayOnOriginalEDFTime(testCase)
[r,w,fit] = fixture();
after = w;
after.delay_sec = [.6;-.003;.004;.002;.1;.8];
after.status(3) = "unconfirmed";
h = plot_auxiliary_alignment(r,w,fit,after);
testCase.addTeardown(@delete,h)
triggers = findall(h,'Tag','auxiliary_triggers');
pulses = findall(triggers,'DisplayName','Observed EDF pulses');
verifyEqual(testCase,pulses.XData,[570 600 750 810]/60)
verifyEqual(testCase,pulses.YData,[1 -2 -252 -248],'AbsTol',1e-10)
for ax = findall(h,'Type','axes')'
    verifyEqual(testCase,ax.XLim,[540 900]/60)
    lines = findall(ax,'Tag','auxiliary_flat_limit');
    verifyEqual(testCase,sort([lines.Value]),[671 696.25]/60)
    lines = findall(ax,'Tag','trigger_gap_limit');
    verifyEqual(testCase,sort([lines.Value]),[600 750]/60)
end
before_ax = findall(h,'Tag','auxiliary_before');
before = findall(before_ax,'DisplayName','EOG (E1 - M2)');
verifyEqual(testCase,before.XData,[570 680 780]/60)
verifyEqual(testCase,before.YData,[1 3 -2],'AbsTol',1e-10)
delivered_ax = findall(h,'Tag','auxiliary_after');
delivered = findall(delivered_ax,'DisplayName','EOG (E1 - M2)');
verifyEqual(testCase,delivered.XData,[570 780]/60)
verifyEqual(testCase,delivered.YData,[-3 2],'AbsTol',1e-10)
layout = findall(h,'Type','tiledlayout');
verifyTrue(testCase,any(contains(string(layout.Title.String),'-251.29 ms')))
verifyTrue(testCase,any(contains(string(layout.Title.String),'25.25 s')))
end

function testTriggerOnlyDoesNotBorrowFromOtherSegmentsOrOutages(testCase)
[r,w,fit] = fixture();
r.status = "trigger only";
w.status(2:4) = "ambiguous";
h = plot_auxiliary_alignment(r,w,fit,[]);
testCase.addTeardown(@delete,h)
verifyEmpty(testCase,findall(h,'Tag','auxiliary_after'))
ax = findall(h,'Tag','auxiliary_before');
verifyEmpty(testCase,findall(ax,'Type','line'))
verifyNotEmpty(testCase,findall(ax,'String','No accepted local physiology'))
layout = findall(h,'Type','tiledlayout');
verifyTrue(testCase,any(contains(string(layout.Title.String),'trigger only')))
end

function testNoFitShowsMeasurementsWithoutResidualClaim(testCase)
[r,w] = fixture();
r(:,{'check_start_sec','check_end_sec','status'}) = [];
h = plot_auxiliary_alignment(r,w,[],[]);
testCase.addTeardown(@delete,h)
ax = findall(h,'Tag','auxiliary_before');
verifyEqual(testCase,ax.XLim,[0 2550]/60)
points = findall(ax,'DisplayName','EOG (E1 - M2)');
verifyEqual(testCase,points.YData,1000*w.delay_sec(2:5)')
verifyEqual(testCase,ax.YLabel.String,'HD delay (ms)')
end

function testMastoidAvailableAcrossTriggerGap(testCase)
[r,w,fit] = fixture();
w.pair(:) = "Mastoid";
after = w;
after.delay_sec = [.6;-.003;.004;.002;.1;.8];
h = plot_auxiliary_alignment(r,w,fit,after);
testCase.addTeardown(@delete,h)
before = findall(findall(h,'Tag','auxiliary_before'),'DisplayName','Mastoid (M1 - M2)');
delivered = findall(findall(h,'Tag','auxiliary_after'),'DisplayName','Mastoid (M1 - M2)');
verifyEqual(testCase,before.YData,[1 3 -2],'AbsTol',1e-10)
verifyEqual(testCase,delivered.YData,[-3 4 2],'AbsTol',1e-10)
verifyEqual(testCase,delivered.Color,before.Color)
end

function [r,w,fit] = fixture()
r = table(1,600,750,671,696.25,-.25129,{[570 600 750 810]}, ...
    {[.001 -.002 -.252 -.248]},540,900,"corroborated",'VariableNames', ...
    {'segment','gap_start_sec','gap_end_sec','flat_start_sec','flat_end_sec', ...
    'shift_sec','pulse_sec','pulse_error_sec','check_start_sec','check_end_sec','status'});
fit = struct('offset_sec',-.2,'drift_sec_per_sec',1e-5);
t = [545;570;680;780;960;880];
w = table([2;1;1;1;1;1],t,repmat("EOG_M2",6,1), ...
    physiology_delay(fit,t)+[.2;.001;.003;-.002;.1;.2], ...
    [repmat("accepted",5,1);"weak"],'VariableNames', ...
    {'segment','time_sec','pair','delay_sec','status'});
end
