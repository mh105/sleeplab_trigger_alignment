function h = plot_usable_range(evidence, subject_code, segment_i)
%PLOT_USABLE_RANGE Explain an automatic reduction of the final segment.
% Display one-second measurements in the native HD data before filtering.
% The trigger clock is used for the time axis, as in the initial lag search.

t = evidence.time_sec/3600;
cutoff = evidence.cutoff_sec/3600;
duration = evidence.duration_sec/3600;
limits = evidence.sd_limits;
ink = [0.11 0.20 0.29];
red = [0.73 0.23 0.08];
green = [0.00 0.40 0.35];
h = figure('Color','w','Name','AUTO usable range shortened');
layout = tiledlayout(h,3,1,'TileSpacing','compact','Padding','compact');
title(layout,sprintf('%s   |   Segment %d   |   AUTO shortened checks to %.1f of %.1f minutes', ...
    subject_code,segment_i,60*cutoff,60*duration),'Interpreter','none', ...
    'FontSize',17,'Color',red)

levels = nexttile(layout,[2 1]);
state = double(evidence.sd > limits(2)) - double(evidence.sd < limits(1));
imagesc(levels,t,1:numel(evidence.labels),state,[-1.5 1.5])
colormap(levels,[0.23 0.43 0.68; 0.88 0.94 0.93; 0.86 0.37 0.16])
cb = colorbar(levels,'Ticks',[-1 0 1],'TickLabels', ...
    {sprintf('< %g',limits(1)),sprintf('%g to %g',limits),sprintf('> %g',limits(2))});
cb.Label.String = 'Standard deviation (\muV)';
set(levels,'YTick',1:numel(evidence.labels),'YTickLabel',evidence.labels, ...
    'TickLabelInterpreter','none','XTickLabel',[],'Tag','usable_range_sources')
title(levels,'HD sources before filtering   |   One-second standard deviation')
xline(levels,cutoff,'--','Color',ink,'LineWidth',2)

counts = nexttile(layout);
plot(counts,t,evidence.bad_count,'Color',ink,'LineWidth',1)
hold(counts,'on')
yline(counts,evidence.min_channels,':','Color',red,'LineWidth',1.5)
xline(counts,cutoff,'--','Color',green,'LineWidth',2)
ylim(counts,[0 12])
set(counts,'Tag','usable_range_counts','YTick',[0 3 6 9 11],'YGrid','on')
title(counts,sprintf(['At least %d sources abnormal from %.2f min to HD end' ...
    '   |   Unvalidated after %.1f min'], ...
    evidence.min_channels,evidence.onset_sec/60,cutoff*60))
ylabel(counts,'Flagged sources')
xlabel(counts,'Hours from first matched trigger in segment')
linkaxes([levels counts],'x')
xlim(counts,[0 duration])
set([levels counts],'FontSize',12,'Box','off')
end
