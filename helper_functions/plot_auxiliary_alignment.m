function h = plot_auxiliary_alignment(outage,windows,timing,confirmed)
%PLOT_AUXILIARY_ALIGNMENT Show the trigger step and local physiological checks.
% Times are pooled seconds from the first matched EDF trigger. Pulse errors
% are measured against the pre-gap trigger fit. The physiological windows
% already use the corrected clock. CONFIRMED contains measured residuals.
if nargin<4, confirmed = []; end
gap = [outage.gap_start_sec outage.gap_end_sec];
flat = [outage.flat_start_sec outage.flat_end_sec];
if all(ismember({'check_start_sec','check_end_sec'},outage.Properties.VariableNames))
    limits = [outage.check_start_sec outage.check_end_sec];
else
    limits = [max(0,gap(1)-1800) gap(2)+1800];
end
ink = [0.11 0.20 0.29];
amber = [0.78 0.44 0.02];
status = "not evaluated";
if ismember('status',outage.Properties.VariableNames)
    status = string(outage.status);
end
h = figure('Color','w','Name','EDF auxiliary timing');
layout = tiledlayout(h,2+~isempty(confirmed),1,'TileSpacing','compact','Padding','compact');
heading = sprintf('EDF auxiliary outage   |   Segment %d   |   Trigger step %+.2f ms   |   Local check   %s', ...
    outage.segment,1000*outage.shift_sec,status);
edges = sprintf('Trigger gap %.3f to %.3f s (grey)   |   Auxiliary flatline %.3f to %.3f s (%.2f s, amber)', ...
    gap,flat,diff(flat));
title(layout,[string(heading);string(edges)],'Color',ink,'FontSize',15,'Interpreter','none')

ax = nexttile(layout);
ax.Tag = 'auxiliary_triggers';
hold(ax,'on')
t = outage.pulse_sec{1};
err = outage.pulse_error_sec{1};
keep = t>=limits(1) & t<=limits(2);
yline(ax,0,'--','Color',[0.38 0.45 0.53],'DisplayName','Pre-gap clock')
plot(ax,t(keep)/60,1000*err(keep),'.','Color',ink,'MarkerSize',14,'DisplayName','Observed EDF pulses')
title(ax,'Original EDF trigger time minus the prediction from the pre-gap clock')
ylabel(ax,'Trigger error (ms)')
legend(ax,'Location','northoutside','Orientation','horizontal','Box','off','AutoUpdate','off')

panels = [ax nexttile(layout)];
panels(2).Tag = 'auxiliary_before';
physiology_panel(panels(2),windows,outage.segment,limits,timing,false)
if ~isempty(confirmed)
    panels(3) = nexttile(layout);
    panels(3).Tag = 'auxiliary_after';
    physiology_panel(panels(3),confirmed,outage.segment,limits,[],true)
end
for ax = panels
    xline(ax,gap/60,'-','Color',[.55 .58 .62],'Tag','trigger_gap_limit','HandleVisibility','off')
    xline(ax,flat/60,'--','Color',amber,'LineWidth',1.5,'Tag','auxiliary_flat_limit','HandleVisibility','off')
end
set(panels,'FontSize',11,'Box','off','YGrid','on')
set(panels(1:end-1),'XTickLabel',[])
xlabel(panels(end),'Minutes from the first matched EDF trigger')
linkaxes(panels,'x')
xlim(panels(1),limits/60)
end

function physiology_panel(ax,w,segment,limits,timing,delivered)
hold(ax,'on')
if delivered
    label = 'Confirmed residuals after resampling';
elseif isempty(timing)
    label = 'Measured delay on the corrected trigger clock   |   No physiological fit available';
else
    label = 'Before resampling   |   Measured delay on the corrected trigger clock minus the recording fit';
end
if delivered || ~isempty(timing)
    ylabel(ax,'Residual (ms)')
    yline(ax,0,'-','Color',[.38 .45 .53],'HandleVisibility','off')
    yline(ax,[-15 15],':','HandleVisibility','off')
    label = [label '   |   Guides at +/-15 ms'];
else
    ylabel(ax,'HD delay (ms)')
end
title(ax,label)
if ~isempty(w)
    w = w(w.segment==segment & w.time_sec>=limits(1) & w.time_sec<=limits(2) & ...
        w.status=="accepted" & isfinite(w.delay_sec),:);
end
if isempty(w)
    text(ax,0.5,0.67,'No accepted local physiology','Units','normalized', ...
        'HorizontalAlignment','center','FontSize',12)
    return
end
pairs = ["EOG_M2","EOG_bipolar","ECG"];
names = ["EOG (E1 - M2)","EOG (E1 - E2)","ECG II"];
colors = [0.00 0.36 0.68; 0.04 0.58 0.46; 0.81 0.30 0.05];
y = w.delay_sec;
if ~isempty(timing)
    y = y-physiology_delay(timing,w.time_sec);
end
if delivered || ~isempty(timing)
    ylim(ax,[-1 1]*max(18,1100*max(abs(y))))
end
for k = 1:numel(pairs)
    rows = w.pair==pairs(k);
    if ~any(rows), continue, end
    plot(ax,w.time_sec(rows)/60,1000*y(rows),'.','Color',colors(k,:), ...
        'MarkerSize',12,'DisplayName',names(k))
end
legend(ax,'Location','northoutside','Orientation','horizontal','Box','off','AutoUpdate','off')
end
