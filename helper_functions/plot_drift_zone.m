function h = plot_drift_zone(probe,timing,issue)
%PLOT_DRIFT_ZONE Inspect local alternatives and the actual delivered delays.
h = figure('Color','w');
delivered = isfield(probe,'delivered');
position = isfield(probe,'context') && ~isempty(probe.context.position);
movement = isfield(probe,'context') && ~isempty(probe.context.movement);
rows = 4+2*delivered+position+movement;
layout = tiledlayout(h,rows,1,'TileSpacing','compact','Padding','compact');
fit = probe.fit;
z = fit.zone;
limits = probe.interval_sec;
[pairs,names,colors] = plot_physiology_pairs();
selected = pairs==probe.pair;
label = sprintf('Segment %d   |   Local timing from %s',probe.candidate.segment,names(selected));
if probe.status=="retained"
    label = ['Common clock retained   |   ' label];
end
if delivered
    if isempty(issue)
        label = [label '   |   Delivery verified'];
    else
        label = [label '   |   DELIVERY REJECTED'];
    end
end
details = string(probe.reason);
if probe.status=="accepted" && isfield(probe,'corroborating_pairs') && ~isempty(probe.corroborating_pairs)
    other = names(ismember(pairs,probe.corroborating_pairs));
    details = details + "   |   Also supported by " + strjoin(other,", ");
end
heading = [string(label);details];
if probe.status=="retained" && isfield(probe,'retention') && isfield(probe.retention,'secondary')
    % A merged probe can include a different proposing pair. Identify the
    % actual exception and distinguish the held-out check from the clock.
    for q = reshape(probe.retention,1,[])
        s = q.secondary;
        if isempty(s), continue, end
        if isfield(q,'position') && q.position
            heading(end+1,1) = sprintf(['WARNING   |   Secondary ECG peak   |   Raw %.2f ms' ...
                '   |   After position validation %.2f ms'],1000*q.raw_max_abs_sec,1000*q.max_abs_sec);
            continue
        end
        heading(end+1,1) = sprintf(['WARNING   |   %s peak residual   |   Common clock %.2f ms' ...
            '   |   Held-out %s fit %.2f ms'],q.pair,1000*q.max_abs_sec,q.pair,1000*s.max_abs_sec);
        heading(end+1,1) = sprintf('Fit excludes %.2f to %.2f min   |   Common clock supported by %s', ...
            s.interval_sec(1)/60,s.interval_sec(2)/60,strjoin(s.witnesses,', '));
        if isfield(s,'m2_warning') && s.m2_warning
            heading(end+1,1) = "Suspected M2 noise   |   Mastoid, bipolar EOG and ECG agree at each disputed peak";
        end
    end
end
title(layout,heading,'Interpreter','none','FontSize',15)
ax = nexttile(layout,[3 1]);
hold(ax,'on')
w = probe.before;
good = w.status=="accepted";
source = sprintf('%g s estimates',probe.width_sec);
if probe.width_sec<1, source = 'Individual QRS delays'; end
if probe.status=="accepted"
    % Zoom around both knots without letting isolated bad beats erase
    % the local time scale. Mark observations beyond the vertical limits.
    margin = max(90,(z(2)-z(1))/2);
    limits = [max(limits(1),z(1)-margin) min(limits(2),z(2)+margin)];
    levels = 1000*(fit.baseline(1)+fit.baseline(2)*limits+[0 z(3)]);
    pad = max(10,abs(diff(levels))/3);
    bounds = [min(levels)-pad max(levels)+pad];
    ylim(ax,bounds)
    out = good & (w.delay_sec*1000<bounds(1) | w.delay_sec*1000>bounds(2));
    for edge = 1:2
        upward = edge==2;
        marker = 'v^';
        outside = out & ((w.delay_sec*1000>bounds(2))==upward);
        plot(ax,w.time_sec(outside)/60,repmat(bounds(edge),nnz(outside),1),marker(edge), ...
            'Color',[.45 .45 .45],'HandleVisibility','off')
    end
    good = good & ~out;
end
plot(ax,w.time_sec(good)/60,w.delay_sec(good)*1000,'.','Color',colors(selected,:), ...
    'DisplayName',source,'MarkerSize',10)
if all(isfinite(z)) && z(2)>z(1)
    local = struct('offset_sec',fit.baseline(1),'drift_sec_per_sec',fit.baseline(2),'zones',z);
    t = physiology_knots(local,limits);
    model_label = 'Local ramp';
    if probe.status~="accepted", model_label = 'Unused ramp'; end
    plot(ax,t/60,1000*physiology_delay(local,t),'-','LineWidth',2,'Color',[.84 .3 .04], ...
        'DisplayName',model_label)
    t = [limits(1) fit.step(1) fit.step(1) limits(2)];
    y = fit.step_baseline(1)+fit.step_baseline(2)*t+[0 0 1 1]*fit.step(2);
    plot(ax,t/60,1000*y,'--','LineWidth',1.5,'Color',[.3 .3 .3],'DisplayName','Alternative jump')
    title(ax,sprintf('Local change %+.2f ms over %.1f s   |   Prediction spread %.2f ms', ...
        1000*z(3),z(2)-z(1),1000*fit.spread_sec))
end
if ~isempty(timing)
    t = physiology_knots(timing,limits);
    plot(ax,t/60,1000*physiology_delay(timing,t),'-','Color',[.02 .53 .38], ...
        'LineWidth',1.8,'DisplayName','Recording model')
end
legend(ax,'Location','northoutside','Orientation','horizontal','Box','off')
ylabel(ax,'HD delay (ms)')
axes_list = ax;
ax = nexttile(layout);
hold(ax,'on')
series = {probe.windows20,probe.windows10,probe.beats};
for i = 1:3
    w = series{i};
    if i<3, w = w(w.pair==probe.pair,:); end
    good = w.status=="accepted";
    plot(ax,w.time_sec(~good)/60,i*ones(nnz(~good),1),'x','Color',[.65 .65 .65])
    color = colors(selected,:);
    if i==3, color = colors(pairs=="ECG",:); end
    plot(ax,w.time_sec(good)/60,i*ones(nnz(good),1),'|','Color',color)
end
yticks(ax,1:3)
yticklabels(ax,{'20 s','10 s','ECG beats'})
ylim(ax,[.5 3.5])
note = 'Gray crosses show excluded estimates   |   Triangles mark off-scale delays';
if isfield(probe,'retention') && isfield(probe.retention,'gap')
    for q = probe.retention
        if q.pair~=probe.pair || isempty(q.gap) || q.status~="within tolerance", continue, end
        w = q.gap.windows(q.gap.windows.selected,:);
        plot(ax,w.time_sec/60,3-w.width_sec/10,'o','Color',[.02 .53 .38],'LineWidth',1.5)
        note = 'Gray crosses show excluded estimates   |   Green circles mark short windows used for the initial gap check';
    end
end
title(ax,note)
axes_list(end+1) = ax;
if position
    ax = nexttile(layout);
    ctx = probe.context;
    stairs(ax,ctx.position_sec/60,ctx.position,'Color',[.34 .22 .63],'LineWidth',1.2)
    ylabel(ax,'Pos. code')
    turns = ctx.transitions;
    note = 'Dashed purple lines mark sustained position changes';
    if isempty(turns)
        note = 'No sustained position changes in the probe interval';
    elseif any(turns.advisory)
        note = 'QRS shape changed near a position change (advisory)   |   Purple lines mark sustained position changes';
    end
    title(ax,note)
    axes_list(end+1) = ax;
end
if movement
    ax = nexttile(layout);
    plot(ax,probe.context.movement_sec/60,probe.context.movement,'Color',[.29 .36 .44])
    ylabel(ax,'Mvmt')
    axes_list(end+1) = ax;
end
if delivered
    ax = nexttile(layout,[2 1]);
    w = probe.confirmed;
    plot(ax,w.time_sec/60,1000*w.delay_sec,'.','Color',[.02 .53 .38])
    yline(ax,0)
    yline(ax,[-15 15],'--')
    ylabel(ax,'Residual (ms)')
    note = "Confirmed delays after resampling";
    if isfield(probe,'position_bias_sec') && probe.position_bias_sec~=0
        note = sprintf('Confirmed ECG residuals after subtracting %+.2f ms bias',1000*probe.position_bias_sec);
    end
    title(ax,note+"   |   Dashed lines at ±15 ms")
    axes_list(end+1) = ax;
end
for ax = axes_list
    if all(isfinite(z)), xline(ax,z(1:2)/60,':','HandleVisibility','off'); end
    if position && ~isempty(turns)
        xline(ax,turns.time_sec/60,'--','Color',[.48 .33 .71],'HandleVisibility','off')
    end
    grid(ax,'on')
    xlim(ax,limits/60)
end
xlabel(axes_list(end),'Minutes since first matched EDF trigger in this segment')
linkaxes(axes_list,'x')
end
