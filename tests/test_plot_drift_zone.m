function tests = test_plot_drift_zone
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'helper_functions'))
testCase.addTeardown(@set,groot,'defaultFigureVisible',get(groot,'defaultFigureVisible'))
set(groot,'defaultFigureVisible','off')
end

function testGapAndPositionAdvisory(testCase)
p = fixture();
p.context.position_sec = [0;180;360];
p.context.position = [1;2;2];
p.context.transitions = table(180,true,'VariableNames',{'time_sec','advisory'});
p.status = "retained";
gap.windows = table([50;80;140;190],[10;10;10;20],logical([1;1;0;1]), ...
    'VariableNames',{'time_sec','width_sec','selected'});
p.retention = struct('pair',"ECG",'gap',gap,'status',"within tolerance");
h = plot_drift_zone(p,[],[]);
testCase.addTeardown(@delete,h)
ax = findall(h,'Type','axes');
verifyNumElements(testCase,ax,4)
for a = ax'
    mark = findall(a,'Type','constantline');
    verifyEqual(testCase,mark.Value,3)
end
pos = ax(arrayfun(@(a)strcmp(a.YLabel.String,'Pos. code'),ax));
verifySubstring(testCase,pos.Title.String,'advisory')
short = findall(h,'Type','line','Marker','o');
verifyEqual(testCase,short.XData,[50 80 190]/60)
verifyEqual(testCase,short.YData,[2 2 1])
end

function testMovementOnlyAndLegacyProbe(testCase)
p = fixture();
p.delivered = p.before;
p.confirmed = p.before;
h = plot_drift_zone(p,[],[]);
testCase.addTeardown(@delete,h)
ax = findall(h,'Type','axes');
verifyNumElements(testCase,ax,4)
move = ax(arrayfun(@(a)strcmp(a.YLabel.String,'Mvmt'),ax));
verifyEqual(testCase,move.Children.XData,[0 1.5 6])
verifyEqual(testCase,move.Children.YData,[0 55 0])
h = plot_drift_zone(rmfield(p,'context'),[],[]);
testCase.addTeardown(@delete,h)
verifyNumElements(testCase,findall(h,'Type','axes'),3)
end

function testRetainedSecondaryWarningShowsBothPeakErrorsAndSupport(testCase)
p = fixture();
p.status = "retained";
% The proposal requiring the warning can be part of a merged probe.
p.retention = struct('pair',{"ECG","EOG_M2"},'max_abs_sec',{.004,.01587}, ...
    'secondary',[], 'gap',[],'status',"within tolerance");
p.retention(2).secondary = struct('witnesses',["Mastoid","EOG_bipolar"], ...
    'interval_sec',[60 300],'max_abs_sec',.01463);
h = plot_drift_zone(p,[],[]);
testCase.addTeardown(@delete,h)
layout = findall(h,'Type','tiledlayout');
heading = string(layout.Title.String);
verifyEqual(testCase,nnz(contains(heading,'WARNING')),1)
verifyTrue(testCase,any(contains(heading,'Common clock 15.87 ms') & ...
    contains(heading,'Held-out EOG_M2 fit 14.63 ms')))
verifyTrue(testCase,any(contains(heading,'1.00 to 5.00 min') & ...
    contains(heading,'Mastoid, EOG_bipolar')))
end

function testIsolatedM2Warning(testCase)
p = fixture();
p.status = "retained";
s = struct('witnesses',["Mastoid","EOG_bipolar"],'interval_sec',[60 300], ...
    'max_abs_sec',.0158,'m2_warning',true);
p.retention = struct('pair',"EOG_M2",'max_abs_sec',.0166,'secondary',s, ...
    'gap',[],'status',"within tolerance");
h = plot_drift_zone(p,[],[]);
testCase.addTeardown(@delete,h)
layout = findall(h,'Type','tiledlayout');
verifyTrue(testCase,any(contains(string(layout.Title.String),'Suspected M2 noise')))
end

function testMastoidLocalFitAndCorroboration(testCase)
p = fixture();
p.pair = "Mastoid";
p.before.pair(:) = "Mastoid";
p.windows10 = p.before;
p.windows20 = p.before;
p.status = "accepted";
p.reason = "Supported temporary rate change";
p.corroborating_pairs = ["ECG";"EOG_M2"];
p.fit = struct('zone',[100 240 .01],'baseline',[.30 0],'spread_sec',.001, ...
    'step',[180 .01],'step_baseline',[.30 0]);
h = plot_drift_zone(p,[],[]);
testCase.addTeardown(@delete,h)
layout = findall(h,'Type','tiledlayout');
heading = string(layout.Title.String);
verifyTrue(testCase,any(contains(heading,'Local timing from Mastoid')))
verifyTrue(testCase,any(contains(heading,'ECG II') & contains(heading,'EOG (E1 - M2)')))
line = findall(h,'DisplayName','10 s estimates');
verifyEqual(testCase,line.YData,300)
end

function p = fixture()
p.candidate.segment = 1;
p.status = "review";
p.reason = "Insufficient local data";
p.interval_sec = [0 360];
p.fit.zone = nan(1,3);
p.width_sec = 10;
p.pair = "ECG";
p.before = table([10;30],[.3;.31],["ECG";"ECG"],["accepted";"weak"], ...
    'VariableNames',{'time_sec','delay_sec','pair','status'});
p.beats = p.before([],:);
p.windows20 = p.before;
p.windows10 = p.before;
p.context = struct('position',[],'movement_sec',[0;90;360],'movement',[0;55;0]);
end
