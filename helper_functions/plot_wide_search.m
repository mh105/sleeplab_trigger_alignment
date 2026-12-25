function h = plot_wide_search(peaks,checks,candidate)
%PLOT_WIDE_SEARCH Inspect the coarse search after a clinical interruption.
% Each point is the strongest absolute correlation in one window. The
% proposed center only locates the subsequent ordinary timing search.
[pairs,names,colors] = plot_physiology_pairs();
ink = [0.11 0.20 0.29];
radius = wide_search_seconds();
h = figure('Color','w','Name','Wide physiological search');
layout = tiledlayout(h,3+2*~isempty(candidate),1,'TileSpacing','compact','Padding','compact');
if isempty(candidate)
    heading = 'No confirmed search center   |   Review required';
else
    methods = strjoin(names(ismember(pairs,candidate.pairs)),' and ');
    heading = sprintf('Retry center %+.3f s   |   %s   |   Discovery %d/10   |   Validation %d/10', ...
        candidate.delay_sec,methods,candidate.discovery_count,candidate.validation_count);
end
title(layout,["Wide physiological search after clinical interruption";string(heading)], ...
    'Interpreter','none','FontSize',15,'Color',ink)

ax = nexttile(layout,[2 1]);
ax.Tag = 'wide_delays';
hold(ax,'on')
yline(ax,0,':','Color',ink,'HandleVisibility','off')
if ~isempty(candidate)
    yline(ax,candidate.delay_sec,'--','Color',ink,'HandleVisibility','off')
end
show_peaks(ax,peaks,peaks.delay_sec,pairs,colors)
ylim(ax,[-1 1]*(radius+5))
ylabel(ax,'HD delay (s)')
title(ax,'Peak lags   |   Positive means HD is late   |   Filled circles show discovery windows and open squares show validation')
for p = 1:numel(pairs)
    plot(ax,NaN,NaN,'o','Color',colors(p,:),'MarkerFaceColor',colors(p,:),'DisplayName',names(p))
end
plot(ax,NaN,NaN,'x','Color',[.55 .58 .62],'DisplayName','Weak peak (|r| < 0.10)')
legend(ax,'Location','northoutside','Orientation','horizontal','Box','off')
if ~any(isfinite(peaks.delay_sec))
    text(ax,.5,.65,'No measurable windows','Units','normalized','HorizontalAlignment','center')
end
if ~isempty(candidate)
    ax.XTickLabel = [];
    detail = nexttile(layout,[2 1]);
    detail.Tag = 'wide_consensus';
    hold(detail,'on')
    yline(detail,0,'-','Color',ink)
    yline(detail,[-100 100],'--','Color',ink)
    show_peaks(detail,peaks,1000*(peaks.delay_sec-candidate.delay_sec),pairs,colors)
    ylim(detail,[-150 150])
    ylabel(detail,'Delay minus center (ms)')
    title(detail,'Within 150 ms of the retry center   |   Dashed guides show the 100 ms tolerance for the pair mean')
    linkaxes([ax detail],'x')
    ax = detail;
end
label = 'Window number';
if ismember('time_sec',peaks.Properties.VariableNames) && ~isempty(peaks)
    label = sprintf('%s   |   Centers %.1f to %.1f min from the first matched EDF trigger in this segment', ...
        label,min(peaks.time_sec)/60,max(peaks.time_sec)/60);
end
xlabel(ax,label)

% Show every pairing, including unconfirmed estimates and vetoes.
ax = nexttile(layout);
ax.Tag = 'wide_pairs';
axis(ax,'off')
n = height(checks);
set(ax,'XLim',[0 1],'YLim',[0 n+1])
columns = [.06 .39 .54 .67 .8];
titles = ["Physiological measures","Center (s)","Discovery","Validation","Result"];
for row = 0:n
    color = ink;
    weight = 'normal';
    if row==0
        labels = titles;
        weight = 'bold';
    else
        c = checks(row,:);
        methods = names(pairs==c.pair_a) + " + " + names(pairs==c.pair_b);
        labels = [methods,"—","—","—",c.status];
        if isfinite(c.delay_sec)
            labels(2:4) = [string(sprintf('%+.3f',c.delay_sec)), ...
                string(c.discovery_count)+"/10",string(c.validation_count)+"/10"];
        end
        if c.status=="confirmed", color = [.02 .43 .31]; end
        if c.status=="conflict", color = [.74 .22 .07]; end
    end
    for j = 1:numel(columns)
        text(ax,columns(j),n+.5-row,labels(j),'Color',color,'FontSize',10, ...
            'FontWeight',weight,'Interpreter','none')
    end
end
end

function show_peaks(ax,w,delay,pairs,colors)
% Small horizontal offsets keep coincident lags from hiding each other.
for p = 1:numel(pairs)
    x = w.window+(p-2.5)*.17;
    measured = w.pair==pairs(p) & isfinite(w.peak_r) & isfinite(delay);
    weak = measured & abs(w.peak_r)<.10;
    odd = measured & ~weak & mod(w.window,2)==1;
    even = measured & ~weak & mod(w.window,2)==0;
    plot(ax,x(weak),delay(weak),'x','Color',[.55 .58 .62],'HandleVisibility','off')
    plot(ax,x(odd),delay(odd),'o','Color',colors(p,:),'MarkerFaceColor',colors(p,:), ...
        'HandleVisibility','off')
    plot(ax,x(even),delay(even),'s','Color',colors(p,:),'LineWidth',1.4,'HandleVisibility','off')
end
set(ax,'XTick',1:20,'XLim',[.5 20.5],'Box','off','YGrid','on','FontSize',11)
end
