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
verifyNumElements(testCase,ax,14)
for a = ax'
    mark = findall(a,'Type','constantline');
    verifyEqual(testCase,mark.Value,3)
end
pos = ax(arrayfun(@(a)isequal(string(a.YLabel.String),"Pos. code"),ax));
verifyNumElements(testCase,pos,2)
verifySubstring(testCase,pos(1).Title.String,'advisory')
short = findall(h,'Type','line','Marker','o');
verifyNumElements(testCase,short,2)
verifyEqual(testCase,short(1).XData,[50 80 190]/60)
verifyEqual(testCase,short(1).YData,[2 2 1])
end

function testMovementOnlyAndLegacyProbe(testCase)
p = fixture();
p.delivered = p.before;
p.confirmed = p.before;
h = plot_drift_zone(p,[],[]);
testCase.addTeardown(@delete,h)
ax = findall(h,'Type','axes');
verifyNumElements(testCase,ax,14)
move = ax(arrayfun(@(a)isequal(string(a.YLabel.String),"Mvmt"),ax));
verifyNumElements(testCase,move,2)
verifyEqual(testCase,move(1).Children.XData,[0 1.5 6])
verifyEqual(testCase,move(1).Children.YData,[0 55 0])
verifyNumElements(testCase,ax(arrayfun(@(a)isequal(string(a.YLabel.String),"Residual (ms)"),ax)),2)
h = plot_drift_zone(rmfield(p,'context'),[],[]);
testCase.addTeardown(@delete,h)
verifyNumElements(testCase,findall(h,'Type','axes'),12)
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
line = findall(findobj(h,'Tag','Mastoid_1'),'DisplayName','10 s estimates');
verifyEqual(testCase,line.YData,300)
verifyNumElements(testCase,findall(h,'DisplayName','Local ramp'),2)
end

function testFourComparisonsOnBothScales(testCase)
p = fixture();
p.status = "retained";
p.pair = "EOG_M2";
p.candidate.pair = "ECG"; % The refined pair supplies the local fit.
p.fit = struct('zone',[175 180 -.013],'baseline',[.3 0],'spread_sec',NaN, ...
    'step',[178 -.012],'step_baseline',[.30 0]);
p.windows10 = repmat(p.before(1,:),4,1);
p.windows10.pair = physiology_pairs()';
p.windows10.time_sec(:) = 170;
p.windows10.delay_sec = (.30:.001:.303)';
p.windows20 = p.windows10;
p.windows20.time_sec(:) = 180;
p.windows20.status(3) = "weak";
p.before = p.windows10(1,:);
timing = struct('offset_sec',.30,'drift_sec_per_sec',1e-5,'zones',[160 190 -.004]);
mapping = get_hd_eeg_channel_mapping({'M2','RD5';'Fp2','R2'});
h = plot_drift_zone(p,timing,[],[],mapping);
testCase.addTeardown(@delete,h)
wide = findobj(h,'Tag','EOG_M2_1');
zoom = findobj(h,'Tag','EOG_M2_2');
verifyEqual(testCase,wide.XLim,[0 6])
verifyLessThan(testCase,diff(zoom.XLim),diff(wide.XLim))
verifyTrue(testCase,any(contains(string(wide.YLabel.String),'RD5')))
bipolar = findobj(h,'Tag','EOG_bipolar_1');
verifyTrue(testCase,any(contains(string(bipolar.YLabel.String),'R2')))
for col = 1:2
    for pair = physiology_pairs()
        ax = findobj(h,'Tag',pair+"_"+col);
        assertNumElements(testCase,ax,1)
        verifyEqual(testCase,ax.YLim,wide.YLim)
        clock = findall(ax,'DisplayName','Recording model');
        verifyEqual(testCase,clock.XData,[0 160 190 360]/60)
        verifyEqual(testCase,clock.YData,1000*physiology_delay(timing,clock.XData*60),'AbsTol',1e-9)
        data = findall(ax,'DisplayName','10 s estimates');
        verifyEqual(testCase,data.YData,1000*p.windows10.delay_sec(p.windows10.pair==pair))
        verifyNumElements(testCase,findall(ax,'DisplayName','Unused ramp'),double(pair==p.pair))
        verifyNumElements(testCase,findall(ax,'DisplayName','Alternative jump'),double(pair==p.pair))
    end
end
layout = findall(h,'Type','tiledlayout');
verifyTrue(testCase,any(contains(string(layout.Title.String),'shorter than one 10 s window')))
verifyFalse(testCase,any(contains(string(layout.Title.String),'NaN')))
end

function testWiderViewRespectsSegmentAndClinicalLimits(testCase)
p = fixture();
p.interval_sec = [1200 2160];
p.candidate.center_sec = 1680;
p.clinical_interval_sec = [1100 2260];
p.regular_width_sec = 60;
p.windows10.time_sec = [2000;2010];
p.windows20 = p.windows10;
p.before = p.windows10;
q = p;
q.interval_sec = [1900 2700];
q.windows10 = repmat(q.windows10(1,:),3,1);
q.windows10.time_sec = [2000;2200;2500];
other = q;
other.candidate.segment = 2;
other.windows10.time_sec(2) = 2100;
regular = q.windows10;
regular.time_sec = [1000;2220;2500];
h = plot_drift_zone(p,[],[],regular,[],{p,q,other});
testCase.addTeardown(@delete,h)
ax = findobj(h,'Tag','ECG_1');
verifyEqual(testCase,ax.XLim,p.clinical_interval_sec/60)
fine = findall(ax,'DisplayName','10 s estimates');
verifyEqual(testCase,fine.XData,[2000 2200]/60)
coarse = findall(ax,'DisplayName','60 s estimates');
verifyEqual(testCase,coarse.XData,2220/60)
end

function testQrsEvidenceOnlyOnCardiacRow(testCase)
p = fixture();
p.width_sec = .25;
p.before = removevars(p.before,'pair');
p.before.time_sec = [160;170];
p.beats = p.before;
h = plot_drift_zone(p,[],[]);
testCase.addTeardown(@delete,h)
beats = findall(h,'DisplayName','Individual QRS delays');
verifyNumElements(testCase,beats,2)
verifyEqual(testCase,beats(1).YData,300)
verifyEmpty(testCase,findall(findobj(h,'Tag','Mastoid_1'),'DisplayName','Individual QRS delays'))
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
