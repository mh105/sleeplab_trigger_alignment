function plot_physiology_coverage(ax,windows,timing,unit,show_segments)
%PLOT_PHYSIOLOGY_COVERAGE Separate accepted measurements from fit eligibility.
% A masked window contributes once, regardless of how many fragments remain.
[pairs,names,colors] = plot_physiology_pairs();
labels = strings(size(pairs));
roles = strings(size(pairs));
if ~isempty(timing)
    if isfield(timing,'support')
        roles(ismember(pairs,timing.support)) = "agreeing fit";
    end
    if isfield(timing,'corroboration') && ~isempty(timing.corroboration)
        evidence = timing.corroboration;
        [found,row] = ismember(pairs,evidence.pair);
        roles(found) = evidence.role(row(found));
    end
    if isfield(timing,'pool') && ~timing.review_required
        roles(ismember(pairs,timing.pool.support) & roles~="agreeing fit") = "pooled support";
    end
    roles(pairs == timing.reference) = "reference";
end
masked = false(size(windows,1),1);
if ~isempty(windows) && ismember('masked',windows.Properties.VariableNames)
    masked = windows.status=="accepted" & windows.masked==1;
end
for p = 1:numel(pairs)
    t = [];
    good = false(0,1);
    if ~isempty(windows)
        rows = windows.pair == pairs(p);
        t = windows.time_sec(rows)/unit;
        good = windows.status(rows) == "accepted";
        partial = masked(rows);
        plot(ax,t(~good),p*ones(nnz(~good),1),'x','Color',[0.60 0.64 0.68],'MarkerSize',5)
        plot(ax,t(good & ~partial),p*ones(nnz(good & ~partial),1),'|', ...
            'Color',colors(p,:),'MarkerSize',10,'LineWidth',1.5)
        if any(partial)
            plot(ax,t(partial),p*ones(nnz(partial),1),'o','Color',colors(p,:), ...
                'MarkerSize',5,'LineWidth',1.2,'Tag','masked_window')
        end
    end
    labels(p) = sprintf('%s   %d/%d',names(p),nnz(good),numel(t));
    if roles(p)~=""
        labels(p) = labels(p) + "   " + roles(p);
    end
end
ticks = 1:numel(pairs);
heading = "Accepted / total   |   Gray crosses mark excluded windows";
if ~isempty(timing) && isfield(timing,'pool')
    heading = "Ordinary peaks accepted / total   |   Pooled comparisons use quality-screened waveforms";
end
if show_segments
    ticks = [0 ticks];
    labels = ["Segment" labels];
    if isempty(timing)
        heading = heading + "   |   Amber segments lack accepted windows";
    else
        heading = heading + "   |   Amber segments lack reference windows";
    end
end
if any(masked)
    note = sprintf('Circles mark %d accepted windows from the recovery pass',nnz(masked));
    if ismember('retained_fraction',windows.Properties.VariableNames)
        retained = windows.retained_fraction(masked);
        if all(isfinite(retained))
            note = [note sprintf('   |   Median retained %.0f%%',100*median(retained))];
        end
    end
    heading = [heading;string(note)];
end
title(ax,heading)
set(ax,'YTick',ticks,'YTickLabel',labels,'TickLabelInterpreter','none', ...
    'YDir','reverse','YLim',[ticks(1)-0.5 ticks(end)+0.5])
end
