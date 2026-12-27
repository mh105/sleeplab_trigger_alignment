function h = plot_terminal_drift(p,issue)
%PLOT_TERMINAL_DRIFT Keep the first correction, residual and delivery distinct.
h = figure('Color','w');
delivered = isfield(p,'confirmed');
layout = tiledlayout(h,2+delivered,1,'TileSpacing','compact','Padding','compact');
label = "Fit pending delivery";
if delivered, label = "Delivery verified"; end
if ~isempty(issue), label = "REVIEW REQUIRED"; end
title(layout,sprintf('Segment %d   |   Drift through recording end   |   %s',p.segment,label))
[pairs,names,colors] = plot_physiology_pairs();
k = pairs==p.pair;
w = p.before;
ref = w.pair==p.pair & w.status=="accepted";
times = w.time_sec(ref);
t = physiology_knots(p.model,p.interval_sec);
ax = nexttile(layout);
plot(ax,times/60,1000*w.delay_sec(ref),'.','Color',colors(k,:))
hold(ax,'on')
plot(ax,t/60,1000*physiology_delay(p.model,t),'-k','LineWidth',1.4)
title(ax,sprintf('%s   |   %d s windows   |   First onset at %.2f min', ...
    names(k),p.width_sec,p.edges(1)/60),'Interpreter','none')
ylabel(ax,'HD delay (ms)')
ax(2) = nexttile(layout);
hold(ax(2),'on')
for j = 0:numel(p.witnesses)
    pair = p.pair;
    bias = 0;
    if j>0
        pair = p.witnesses(j).pair;
        bias = p.witnesses(j).bias_sec;
    end
    rows = w.pair==pair & w.status=="accepted";
    x = w.time_sec(rows);
    y = w.delay_sec(rows)-physiology_delay(p.initial_model,x)-bias;
    idx = pairs==pair;
    plot(ax(2),x/60,y*1000,'.','Color',colors(idx,:), ...
        'DisplayName',sprintf('%s (bias %+.2f ms)',names(idx),1000*bias))
end
plot(ax(2),t/60,1000*(physiology_delay(p.model,t)-physiology_delay(p.initial_model,t)), ...
    '-k','LineWidth',1.5,'DisplayName','Secondary correction')
legend(ax(2),'Location','northwest','Box','off','Interpreter','none')
ylabel(ax(2),'Residual (ms)')
note = 'No secondary correction';
if ~isempty(p.secondary)
    note = sprintf('Secondary fit %s   |   p95 %.2f ms   |   spread %.2f ms   |   slope deviation %.1f%%', ...
        p.secondary.status,1000*p.secondary.p95_sec,1000*p.secondary.spread_sec, ...
        100*p.secondary.slope_deviation);
end
title(ax(2),note)
if delivered
    ax(3) = nexttile(layout);
    plot(ax(3),p.confirmed.time_sec/60,1000*p.confirmed.delay_sec,'.','Color',colors(k,:))
    yline(ax(3),[-15 15],'--')
    ylabel(ax(3),'Residual (ms)')
    q = p.verification;
    used = unique(q.source(q.source~=p.pair));
    note = "Confirmed primary windows";
    if ismember('reference_bias_sec',q.Properties.VariableNames) && q.reference_bias_sec(1)~=0
        note = string(sprintf('Confirmed ECG residuals after subtracting %+.2f ms bias', ...
            1000*q.reference_bias_sec(1)));
    end
    if ~isempty(used), note = note+"   |   Secondary boundary support from "+strjoin(used,", "); end
    title(ax(3),note,'Interpreter','none')
end
for a = ax
    xline(a,p.edges(1:end-1)/60,':','HandleVisibility','off')
    grid(a,'on')
    xlim(a,p.interval_sec/60)
end
linkaxes(ax,'x')
xlabel(ax(end),'Minutes since first matched trigger in this segment')
end
