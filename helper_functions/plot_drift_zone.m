function h = plot_drift_zone(probe,timing,issue,regular,mapping,probes)
%PLOT_DRIFT_ZONE Compare all measured delays around one local proposal.
% REGULAR and TIMING use seconds from this segment's first matched pulse.
% Neighboring probes add display context only. Never extend a local fit.
if nargin<4, regular = []; end
if nargin<5, mapping = []; end
if nargin<6, probes = {}; end
delivered = isfield(probe,'delivered');
position = isfield(probe,'context') && ~isempty(probe.context.position);
movement = isfield(probe,'context') && ~isempty(probe.context.movement);
fit = probe.fit;
z = fit.zone;
model = all(isfinite(z)) && z(2)>z(1);
views = plot_intervals(probe,model,~isempty(regular));
[grids,ctx] = plot_observations(probe,regular,probes,views(1,:));
[pairs,names] = plot_physiology_pairs();
selected = pairs==probe.pair;
[~,order] = ismember(unique([probe.pair "Mastoid" "EOG_M2" "EOG_bipolar" "ECG"],'stable'),pairs);
labels = pair_labels(mapping);
h = figure('Color','w','Position',[50 50 1600 900]);
layout = tiledlayout(h,9+2*delivered+position+movement,2,'TileSpacing','compact','Padding','compact');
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
if model
    ramp = 'Local ramp';
    if probe.status~="accepted", ramp = 'Unused ramp'; end
    summary = sprintf('%s %+.2f ms over %.1f s',ramp,1000*z(3),z(2)-z(1));
    if z(2)-z(1)<probe.width_sec
        summary = [summary sprintf(' (shorter than one %g s window)',probe.width_sec)];
    elseif isfinite(fit.spread_sec)
        summary = [summary sprintf('   |   Prediction spread %.2f ms',1000*fit.spread_sec)];
    end
    heading(2) = summary+"   |   "+heading(2);
end
title(layout,heading,'Interpreter','none','FontSize',11,'FontWeight','normal')
xlabel(layout,'Time from the first matched trigger in this segment (min:sec)     |     Positive delay means HD-EEG is late')
bounds = delay_limits(grids,probe,timing,views(1,:),model);
columns = ["Wider view" "Close-up"];
for col = 1:2
    limits = views(col,:);
    panels = gobjects(1,5+delivered+position+movement);
    for row = 1:4
        i = order(row);
        ax = nexttile(layout,col+4*(row-1),[2 1]);
        ax.Tag = char(pairs(i)+"_"+col);
        hold(ax,'on')
        ylim(ax,bounds)
        if ~isempty(timing)
            t = fit_times(timing,views(1,:));
            plot(ax,t/60,1000*physiology_delay(timing,t),'-','Color',[.02 .53 .38], ...
                'LineWidth',1.8,'DisplayName','Recording model')
        end
        if selected(i) && model
            local_models(ax,fit,probe.interval_sec,ramp)
        end
        plot_estimates(ax,grids,pairs(i),limits,bounds)
        if col==1
            ylabel(ax,labels{i}+string(char(8195)),'Rotation',0,'HorizontalAlignment','right', ...
                'VerticalAlignment','middle','Interpreter','none','FontWeight','bold')
        end
        if row==1
            caption = columns(col)+"   |   HD delay (ms)";
            if model && col==2
                edges = round(10*z(1:2))/10;
                times = compose('%d:%04.1f',floor(edges(:)/60),mod(edges(:),60));
                caption = caption+"   |   Shaded interval "+times(1)+" to "+times(2);
            end
            title(ax,caption,'FontSize',11)
            if col==1
                key = legend(ax,'Orientation','horizontal','Box','off','AutoUpdate','off', ...
                    'FontSize',10,'Interpreter','none');
                key.Layout.Tile = 'north';
            end
        end
        panels(row) = ax;
    end
    tile = 16+col;
    if delivered
        ax = nexttile(layout,tile,[2 1]);
        w = probe.confirmed;
        plot(ax,w.time_sec/60,1000*w.delay_sec,'.','Color',[.02 .53 .38])
        yline(ax,0)
        yline(ax,[-15 15],'--')
        ylabel(ax,'Residual (ms)')
        note = "Confirmed "+probe.pair+" after resampling";
        if isfield(probe,'position_bias_sec') && probe.position_bias_sec~=0
            note = note+sprintf(' minus %+.2f ms position bias',1000*probe.position_bias_sec);
        end
        title(ax,note+"   |   Dashed lines at ±15 ms",'Interpreter','none','FontSize',9)
        panels(5) = ax;
        tile = tile+4;
    end
    ax = nexttile(layout,tile);
    plot_coverage(ax,probe)
    panels(5+delivered) = ax;
    if position
        tile = tile+2;
        ax = nexttile(layout,tile);
        stairs(ax,ctx.position_sec/60,ctx.position,'Color',[.34 .22 .63],'LineWidth',1.2)
        ylabel(ax,'Pos. code')
        turns = ctx.transitions;
        if ~isempty(turns)
            note = 'Dashed purple lines mark sustained position changes';
            if any(turns.advisory)
                note = 'QRS shape changed near a position change (advisory)';
            end
            title(ax,note,'FontSize',9)
        end
        panels(6+delivered) = ax;
    end
    if movement
        ax = nexttile(layout,tile+2);
        plot(ax,ctx.movement_sec/60,ctx.movement,'Color',[.29 .36 .44])
        ylabel(ax,'Mvmt')
        panels(end) = ax;
    end
    for ax = panels
        if model
            xregion(ax,z(1)/60,z(2)/60,'FaceColor',[.95 .53 .12],'FaceAlpha',.17, ...
                'HandleVisibility','off')
        end
        if position && ~isempty(turns)
            xline(ax,turns.time_sec/60,'--','Color',[.48 .33 .71],'HandleVisibility','off')
        end
    end
    set(panels,'XLim',limits/60,'XGrid','on','YGrid','on','GridAlpha',.13, ...
        'FontSize',9,'Box','off','TickLength',[0 0],'Color',[.975 .983 .995])
    ticks = panels(end).XTick;
    sec = round(60*ticks(:));
    set(panels,'XTick',ticks,'XTickLabel',[])
    xticklabels(panels(end),compose('%d:%02d',floor(sec/60),mod(sec,60)))
    linkaxes(panels,'x')
end
end

function views = plot_intervals(p,model,extend)
wide = p.interval_sec;
center = mean(wide);
span = 0;
if model
    center = mean(p.fit.zone(1:2));
    span = diff(p.fit.zone(1:2));
elseif isfield(p.candidate,'center_sec') || istable(p.candidate)
    center = p.candidate.center_sec;
end
if extend && isfield(p,'clinical_interval_sec')
    % Include the fitted neighborhood plus twelve minutes on either side of
    % its change, without crossing a clinical outage or a segment edge.
    limits = p.clinical_interval_sec;
    wide = [max(limits(1),min(wide(1),center-720)) min(limits(2),max(wide(2),center+720))];
end
margin = max(90,span/2);
half = min(span/2+margin, max(span/2,diff(wide)*.4));
zoom = [max(wide(1),center-half) min(wide(2),center+half)];
views = [wide;zoom];
end

function [grids,ctx] = plot_observations(p,regular,probes,limits)
% Use only overlapping neighborhoods. Keep the original evidence for
% duplicate centers. No extra samples contribute to any timing decision.
ctx = [];
if isfield(p,'context'), ctx = p.context; end
short = {p.windows10,p.windows20};
for j = 1:numel(probes)
    q = probes{j};
    if q.candidate.segment~=p.candidate.segment || isequal(q.interval_sec,p.interval_sec) || ...
            q.interval_sec(2)<=p.interval_sec(1) || q.interval_sec(1)>=p.interval_sec(2)
        continue
    end
    short{1} = [short{1};q.windows10];
    short{2} = [short{2};q.windows20];
    if ~isempty(ctx) && isfield(q,'context')
        for field = ["position" "movement"]
            times = field+"_sec";
            if isempty(ctx.(field)) || isempty(q.context.(field)), continue, end
            [t,idx] = unique([ctx.(times)(:);q.context.(times)(:)]);
            x = [ctx.(field)(:);q.context.(field)(:)];
            ctx.(times) = t;
            ctx.(field) = x(idx);
        end
    end
end
grids = struct('data',short,'name',{'10 s estimates','20 s estimates'}, ...
    'style',{'.','d'},'size',{10,4},'color',{[.04 .35 .68],[.42 .30 .68]});
for j = 1:2
    w = grids(j).data;
    [~,idx] = unique(w(:,{'time_sec','pair'}),'rows','stable');
    grids(j).data = w(idx,:);
end
if ~isempty(regular)
    grids(end+1) = struct('data',regular,'name',sprintf('%g s estimates',p.regular_width_sec), ...
        'style','s','size',5,'color',[.38 .46 .55]);
end
if p.width_sec<1
    beats = p.before;
    beats.pair = repmat("ECG",height(beats),1);
    grids(end+1) = struct('data',beats,'name','Individual QRS delays', ...
        'style','.','size',5,'color',[.23 .47 .62]);
end
for j = 1:numel(grids)
    w = grids(j).data;
    keep = w.status=="accepted" & isfinite(w.delay_sec) & ...
        w.time_sec>=limits(1) & w.time_sec<=limits(2);
    grids(j).data = w(keep,:);
end
end

function labels = pair_labels(mapping)
if isempty(mapping), mapping = get_hd_eeg_channel_mapping(); end
[~,idx] = ismember({'VEOGL','M2','Fp2'},mapping(:,1));
hd = string(mapping(idx,2));
labels = {["EOG_M2";"EDF  E1 - M2";"HD  "+hd(1)+" - "+hd(2)], ...
    ["Bipolar EOG";"EDF  E1 - E2";"HD  "+hd(1)+" - "+hd(3)], ...
    ["ECG";"EDF  ECG II";"HD  Lm - Rm"], ...
    ["Mastoid";"EDF  M1 - M2";"HD  Lm - Rm"]};
end

function bounds = delay_limits(grids,p,timing,limits,model)
% A single spurious peak, especially a neighboring heartbeat, must not
% flatten all four panels. Indicate outliers at the common limits.
y = [];
for j = 1:numel(grids)
    y = [y;grids(j).data.delay_sec]; %#ok<AGROW>
end
anchor = [];
if ~isempty(timing)
    anchor = physiology_delay(timing,fit_times(timing,limits));
end
if model
    f = p.fit;
    anchor = [anchor f.baseline(1)+f.baseline(2)*p.interval_sec+[0 f.zone(3)]];
end
anchor = 1000*anchor(isfinite(anchor));
if isempty(anchor), anchor = 1000*median(y); end
if isempty(y) && all(isnan(anchor)), anchor = 0; end
low = min(anchor);
high = max(anchor);
pad = max(25,high-low);
y = y*1000;
y = y(y>=low-pad & y<=high+pad);
lo = min([low;y]);
hi = max([high;y]);
margin = max(4,(24-hi+lo)/2);
bounds = [lo-margin hi+margin];
end

function local_models(ax,fit,limits,ramp)
local = struct('offset_sec',fit.baseline(1),'drift_sec_per_sec',fit.baseline(2),'zones',fit.zone);
t = physiology_knots(local,limits);
plot(ax,t/60,1000*physiology_delay(local,t),'-','LineWidth',1.6,'Color',[.84 .3 .04], ...
    'DisplayName',ramp)
t = [limits(1) fit.step(1) fit.step(1) limits(2)];
y = fit.step_baseline(1)+fit.step_baseline(2)*t+[0 0 1 1]*fit.step(2);
plot(ax,t/60,1000*y,'--','LineWidth',1.3,'Color',[.3 .3 .3],'DisplayName','Alternative jump')
end

function plot_estimates(ax,grids,pair,limits,bounds)
observed = false;
for j = 1:numel(grids)
    g = grids(j);
    if strcmp(g.name,'Individual QRS delays') && pair~="ECG", continue, end
    w = g.data;
    use = w.pair==pair & w.time_sec>=limits(1) & w.time_sec<=limits(2);
    observed = observed || any(use);
    t = w.time_sec(use)/60;
    y = w.delay_sec(use)*1000;
    % Mark observations outside the shared scale at the nearest edge.
    for k = 1:2
        marker = 'v^';
        out = (2*k-3)*(y-bounds(k))>0;
        if any(out)
            plot(ax,t(out),repmat(bounds(k),nnz(out),1),marker(k),'Color',g.color, ...
                'HandleVisibility','off','Clipping','off','MarkerSize',5)
        end
    end
    inside = y>=bounds(1) & y<=bounds(2);
    plot(ax,t(inside),y(inside),g.style,'MarkerSize',g.size,'Color',g.color,'DisplayName',g.name)
end
if ~observed
    text(ax,.5,.18,'No accepted estimates','Units','normalized','HorizontalAlignment','center')
end
end

function plot_coverage(ax,probe)
hold(ax,'on')
series = {probe.windows20,probe.windows10,probe.beats};
for i = 1:3
    w = series{i};
    if i<3, w = w(w.pair==probe.pair,:); end
    good = w.status=="accepted";
    plot(ax,w.time_sec(~good)/60,i*ones(nnz(~good),1),'x','Color',[.65 .65 .65])
    color = [.04 .35 .68];
    if i==3, color = [.81 .30 .05]; end
    plot(ax,w.time_sec(good)/60,i*ones(nnz(good),1),'|','Color',color)
end
yticks(ax,1:3)
yticklabels(ax,{'20 s','10 s','ECG beats'})
ylim(ax,[.5 3.5])
note = 'Gray crosses mark excluded estimates   |   Triangles mark off-scale delays';
if isfield(probe,'retention') && isfield(probe.retention,'gap')
    for q = probe.retention
        if q.pair~=probe.pair || isempty(q.gap) || q.status~="within tolerance", continue, end
        w = q.gap.windows(q.gap.windows.selected,:);
        plot(ax,w.time_sec/60,3-w.width_sec/10,'o','Color',[.02 .53 .38],'LineWidth',1.5)
        note = 'Gray crosses mark excluded estimates   |   Green circles mark gap checks';
    end
end
title(ax,probe.pair+" fit coverage   |   "+note,'FontSize',9,'Interpreter','none')
end
