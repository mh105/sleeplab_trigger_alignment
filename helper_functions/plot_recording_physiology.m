function h = plot_recording_physiology(windows, timing, segments, after, failure)
%PLOT_RECORDING_PHYSIOLOGY Show the common fit and its verification on EDF time.
% Window times and segment starts are relative to the first matched EDF
% trigger. AFTER stores the measured residuals of the actual resampled data.
% Pass [] for unavailable results so a failed run still shows its evidence.

pairs = ["EOG_M2","EOG_bipolar","ECG"];
names = ["EOG (E1 - M2)","EOG (E1 - E2)","ECG II"];
colors = [0.00 0.36 0.68; 0.04 0.58 0.46; 0.81 0.30 0.05];
ink = [0.11 0.20 0.29];
amber = [0.78 0.44 0.02];
start = segments.start_sec;
stop = start + segments.edf_duration_sec;
unit = 3600;
label = 'Hours from first matched EDF trigger';
if stop(end) < 3600
    unit = 60;
    label = 'Minutes from first matched EDF trigger';
end
has_fit = ~isempty(timing);
has_delivery = ~isempty(after);
has_restarts = has_fit && isfield(timing,'restarts') && ~isempty(timing.restarts);
h = figure('Color','w','Name','Recording-wide physiological timing');
layout = tiledlayout(h,2+has_fit+has_delivery,1,'TileSpacing','compact','Padding','compact');
heading = "Recording-wide physiological timing";
if has_fit
    heading = heading + sprintf('   |   %s   |   First trigger %+.2f ms   |   Drift %+.3f ppm', ...
        names(pairs == timing.reference),1000*timing.offset_sec,1e6*timing.drift_sec_per_sec);
end
if has_restarts
    r = timing.restarts;
    changes = compose("Segment %d   %+.2f ms",r.after_segment,1000*r.shift_sec);
    if numel(changes)>3
        changes = [changes(1:3); compose("%d more",numel(changes)-3)];
    end
    heading = [heading; "Teal dashes bound EDF flatlines   |   Offset shifts   |   " + strjoin(changes,'   |   ')];
end
if ~isempty(failure)
    reason = regexprep(failure.message,'\s+',' ');
    if numel(reason) > 130
        reason = [reason(1:127) '...'];
    end
    heading = [heading; "REJECTED   |   " + reason];
end
title(layout,heading,'Color',ink,'Interpreter','none','FontSize',15)

delay = nexttile(layout);
hold(delay,'on')
delay.Tag = 'recording_delay';
ylabel(delay,'HD delay (ms)')
title(delay,'Delay after trigger alignment   |   Positive values mean HD appears late')
panels = delay;
if has_fit
    residual = nexttile(layout);
    hold(residual,'on')
    residual.Tag = 'recording_residual';
    title(residual,'Measured delay minus the common fit   |   Dotted guides separate the ten time bins')
    bins = linspace(timing.usable_sec(1),timing.usable_sec(2),11);
    xline(residual,bins(2:10)/unit,':','Color',[0.56 0.60 0.64])
    yline(residual,0,'Color',ink)
    ylabel(residual,'Residual (ms)')
    panels = [panels residual];
end
if has_delivery
    delivered = nexttile(layout);
    hold(delivered,'on')
    delivered.Tag = 'recording_delivered';
    title(delivered,'Confirmed windows after resampling   |   Measured against the original clinical EDF')
    yline(delivered,0,'Color',ink)
    ylabel(delivered,'Residual (ms)')
    panels = [panels delivered];
end

coverage = nexttile(layout);
hold(coverage,'on')
coverage.Tag = 'recording_coverage';
counts = names + "   0/0";
supported = false(height(segments),1);
for p = 1:numel(pairs)
    style = {'.','Color',colors(p,:),'MarkerSize',9,'DisplayName',names(p)};
    if has_delivery
        keep = after.pair == pairs(p) & after.status == "accepted";
        plot(delivered,after.time_sec(keep)/unit,1000*after.delay_sec(keep),style{:})
    end
    if isempty(windows)
        continue
    end
    rows = windows.pair == pairs(p);
    keep = rows & windows.status == "accepted";
    excluded = rows & ~keep;
    counts(p) = sprintf('%s   %d/%d',names(p),nnz(keep),nnz(rows));
    plot(coverage,windows.time_sec(excluded)/unit,p*ones(nnz(excluded),1), ...
        'x','Color',[0.66 0.69 0.72],'MarkerSize',5)
    if ~any(keep)
        continue
    end
    t = windows.time_sec(keep);
    y = windows.delay_sec(keep);
    plot(coverage,t/unit,p*ones(size(t)),'|','Color',colors(p,:),'LineWidth',1.5,'MarkerSize',10)
    plot(delay,t/unit,1000*y,style{:})
    if has_fit
        plot(residual,t/unit,1000*(y-physiology_delay(timing,t)),style{:})
    end
    if ~has_fit || pairs(p) == timing.reference
        supported(windows.segment(keep)) = true;
    end
end
if has_fit
    t = timing.usable_sec;
    knots = fit_times(timing,t);
    plot(delay,knots/unit,1000*physiology_delay(timing,knots), ...
        '-','Color',ink,'LineWidth',1.8,'DisplayName','Recording-wide fit')
    if t(1) > 0 || t(2) < stop(end)
        outer = [fit_times(timing,[0 t(1)]) NaN fit_times(timing,[t(2) stop(end)])];
        plot(delay,outer/unit,1000*physiology_delay(timing,outer), ...
            '--','Color',ink,'LineWidth',1.5,'DisplayName','Extrapolated outside checks')
    end
end
if isempty(windows) || ~any(windows.status == "accepted")
    text(delay,0.5,0.5,'No accepted physiological windows','Units','normalized', ...
        'HorizontalAlignment','center','FontSize',13)
else
    legend(delay,'Location','northoutside','Orientation','horizontal','Box','off','AutoUpdate','off')
end

% Segment strips preserve actual EDF gaps, even where no measurements exist.
for s = 1:height(segments)
    color = ink;
    if ~supported(s)
        color = amber;
    end
    x = [start(s) stop(s)]/unit;
    patch(coverage,x([1 2 2 1]),[-0.34 -0.34 0.34 0.34],color, ...
        'EdgeColor','none','Tag','segment_strip')
    if segments.edf_duration_sec(s) > 0.02*stop(end)
        text(coverage,mean(x),0,num2str(s),'Color','w','HorizontalAlignment','center')
    end
end
note = "Amber segments have no accepted windows";
if has_fit
    note = "Amber segments have no accepted reference windows";
end
title(coverage,"Before resampling   |   Gray crosses mark excluded windows   |   " + note)
set(coverage,'YTick',0:3,'YTickLabel',["Segment" counts],'YDir','reverse','YLim',[-0.5 3.5])
xlabel(coverage,label)
set(panels,'YGrid','on','XTickLabel',[])
panels = [panels coverage];
boundaries = unique([start(2:end); stop(1:end-1)]);
last = start + segments.last_pair_sec;
transition = last(last < stop);
cuts = [];
if all(ismember({'usable_start_sec','usable_end_sec'},segments.Properties.VariableNames))
    lo = start+segments.usable_start_sec;
    hi = start+segments.usable_end_sec;
    cuts = [lo(lo>start); hi(hi<stop)];
elseif has_fit
    cuts = timing.usable_sec(timing.usable_sec > 0 & timing.usable_sec < stop(end));
end
for ax = panels
    if ~isempty(boundaries)
        xline(ax,boundaries/unit,'-','Color',[0.63 0.66 0.70],'Tag','segment_boundary')
    end
    if ~isempty(transition)
        xline(ax,transition/unit,'--','Color',[0.42 0.30 0.64],'LineWidth',1.6,'Tag','last_pair')
    end
    if ~isempty(cuts)
        xline(ax,cuts/unit,'--','Color',[0.75 0.15 0.06],'LineWidth',1.6,'Tag','usable_limit')
    end
    if has_restarts
        xline(ax,[r.flat_start_sec; r.flat_end_sec]/unit,'--','Color',[0.01 0.47 0.47], ...
            'LineWidth',1.6,'Tag','edf_flatline_limit')
    end
end
if ~isempty(transition)
    title(delay,'Delay after trigger alignment   |   Purple dashes mark the last measured trigger pair')
end
if ~isempty(cuts)
    title(delay,'Delay after trigger alignment   |   Red dashes mark the limits of physiological checks')
end
set(panels,'FontSize',11,'Box','off')
linkaxes(panels,'x')
xlim(delay,[0 stop(end)/unit])
end

function t = fit_times(timing,interval)
% Keep observed slope changes, but never draw a ramp through a restart.
% The flatline and the gap between matched triggers need not coincide.
if ~isfield(timing,'restarts') || isempty(timing.restarts)
    t = physiology_knots(timing,interval);
    return
end
r = timing.restarts;
left = max(interval(1),[interval(1); r.gap_end_sec]);
right = min(interval(2),[r.gap_start_sec; interval(2)]);
t = [];
for i = find(left<right)'
    if ~isempty(t), t(end+1) = NaN; end %#ok<AGROW>
    t = [t physiology_knots(timing,[left(i) right(i)])]; %#ok<AGROW>
end
end
