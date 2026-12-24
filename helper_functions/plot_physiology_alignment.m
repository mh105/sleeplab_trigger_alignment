function h = plot_physiology_alignment(windows, timing, duration_sec, ...
    segment_i, trigger_residuals, usable_sec, checks)
%PLOT_PHYSIOLOGY_ALIGNMENT Show timing evidence for one trigger segment.
%   TIMING is the result of fit_physiology_alignment, or [] on rejection.
%   Rejected windows appear only in the coverage plot. Their candidate lags
%   can be arbitrarily far from the measurements used for alignment.
%   Optional TRIGGER_RESIDUALS contains the observed EDF pulse times
%   relative to the first matched pulse (time_sec) and measured minus
%   fitted EDF time (residual_sec). Show these even if physiology fails.
%   USABLE_SEC limits the displayed fit without cropping trigger residuals.
%   CHECKS shows local steps, including brackets across missing evidence.
%   The recording-wide line is expressed in segment-local time.

if nargin < 6
    usable_sec = [0 duration_sec];
end

pairs = ["EOG_M2", "EOG_bipolar", "ECG"];
names = ["EOG (E1 - M2)", "EOG (E1 - E2)", "ECG II"];
colors = [0.00 0.36 0.68; 0.04 0.58 0.46; 0.81 0.30 0.05];
ink = [0.11 0.20 0.29];
if duration_sec >= 3600
    unit = 3600;
    time_label = 'Hours from first matched trigger in segment';
else
    unit = 60;
    time_label = 'Minutes from first matched trigger in segment';
end
span = [0 duration_sec] / unit;
has_fit = ~isempty(timing);
has_restarts = has_fit && isfield(timing,'restarts') && ~isempty(timing.restarts);
has_triggers = nargin >= 5 && ~isempty(trigger_residuals);
has_checks = nargin >= 7 && ~isempty(checks);
leading = has_triggers && trigger_residuals.time_sec(end) < duration_sec-1;
h = figure('Color', 'w');
layout = tiledlayout(h, 3 + 2*has_fit + 2*has_triggers + 3*has_checks, 1, 'TileSpacing', 'compact', ...
    'Padding', 'compact');
delay = nexttile(layout, [2 1]);
hold(delay, 'on')
ylabel(delay, 'HD delay (ms)')
title(delay, 'HD time after trigger alignment minus clinical EDF time   |   Positive means HD appears late')
if has_fit
    residual = nexttile(layout, [2 1]);
    hold(residual, 'on')
    yline(residual, 0, '-', 'Color', ink)
    title(residual, 'Physiology residual   |   Measured HD delay minus the selected fit')
    ylabel(residual, 'Residual (ms)')
    endpoints = physiology_delay(timing,usable_sec);
    source = names(pairs == timing.reference) + " recording-wide fit";
    if isempty(windows) || ~any(windows.status == "accepted" & windows.pair == timing.reference)
        source = source + " (projected)";
    end
    summary = sprintf('Segment %d   |   %s   |   Start %+.2f ms   |   Change %+.2f ms', ...
        segment_i, source, 1000*endpoints(1), ...
        1000*diff(endpoints));
    panels = [delay residual];
else
    summary = sprintf('Segment %d   |   Physiological alignment rejected', segment_i);
    panels = delay;
end
restricted = ~isequal(usable_sec,[0 duration_sec]);
if leading
    summary = [summary sprintf('   |   LEADING, last pair at %.1f min',trigger_residuals.time_sec(end)/60)];
end
if restricted
    summary = [summary sprintf('   |   QC %.1f to %.1f min',usable_sec/60)];
end
if has_restarts
    r = timing.restarts;
    summary = [string(summary); edf_restart_heading(r)];
end
title(layout, summary, 'FontSize', 16, 'Color', ink)

if has_triggers
    trigger = nexttile(layout, [2 1]);
    plot(trigger, trigger_residuals.time_sec/unit, ...
        1000*trigger_residuals.residual_sec, '.', ...
        'Color', [0.42 0.30 0.64], 'MarkerSize', 9)
    yline(trigger, 0, '-', 'Color', ink)
    title(trigger, 'Trigger residual   |   Observed EDF pulse time minus fitted EDF pulse time')
    ylabel(trigger, 'Residual (ms)')
    set(trigger, 'Tag', 'trigger_residual')
    panels = [panels trigger];
end

if has_checks
    steps = nexttile(layout,[2 1]);
    hold(steps,'on')
    for p = 1:3
        rows = checks(checks.pair == pairs(p),:);
        if isempty(rows)
            continue
        end
        plot(steps, (rows.before_sec+rows.after_sec)/(2*unit), ...
            1000*rows.step_sec,'.','Color',colors(p,:),'MarkerSize',9)
    end
    yline(steps,[-50 50],'--','Color',[0.7 0.2 0.1])
    ylabel(steps,'Step (ms)')
    title(steps,'Projected interval and transition   |   Minimum step threshold ±50 ms')
    set(steps,'Tag','physiology_steps')
    panels = [panels steps];
    for k = find(checks.is_failure)'
        xline(steps,[checks.before_sec(k) checks.after_sec(k)]/unit, ...
            '-','Color',[0.8 0.1 0.1],'LineWidth',1.5)
    end
end
coverage = nexttile(layout,[1+has_checks 1]);
hold(coverage, 'on')
counts = strings(1,3);
for p = 1:3
    if isempty(windows)
        counts(p) = names(p) + "   0/0";
        continue
    end
    rows = windows(windows.pair == pairs(p),:);
    good = rows.status == "accepted";
    t = rows.time_sec(good);
    plot(delay, t/unit, 1000*rows.delay_sec(good), '.', ...
        'Color', colors(p,:), 'MarkerSize', 10, 'DisplayName', names(p))
    if has_fit
        fitted = physiology_delay(timing,t);
        plot(residual, t/unit, 1000*(rows.delay_sec(good)-fitted), '.', ...
            'Color', colors(p,:), 'MarkerSize', 10, 'DisplayName', names(p))
    end
    plot(coverage, rows.time_sec(~good)/unit, p*ones(nnz(~good),1), ...
        'x', 'Color', [0.56 0.60 0.64], 'MarkerSize', 6)
    plot(coverage, t/unit, p*ones(nnz(good),1), '|', ...
        'Color', colors(p,:), 'MarkerSize', 11, 'LineWidth', 1.5)
    counts(p) = sprintf('%s   %d/%d', names(p), nnz(good), height(rows));
end
if has_fit
    knots = fit_times(timing,usable_sec);
    plot(delay, knots/unit, 1000*physiology_delay(timing,knots), '--', 'Color', ink, ...
        'LineWidth', 1.8, 'DisplayName', 'Selected fit')
end
if isempty(windows) || ~any(windows.status == "accepted")
    if isempty(windows)
        message = 'Segment too short for a measurement window';
    else
        message = 'No windows passed the signal and peak checks';
    end
    text(delay, 0.5, 0.5, message, 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'FontSize', 13)
else
    legend(delay, 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off')
end

title(coverage, 'Accepted windows / total by pair     |     Gray crosses mark excluded windows')
set(coverage, 'YTick', 1:3, 'YTickLabel', counts, 'YDir', 'reverse', ...
    'YLim', [0.5 3.5], 'Tag', 'physiology_coverage')
xlabel(coverage, time_label)
set(delay, 'Tag', 'physiology_delay')
if has_fit
    set(residual, 'Tag', 'physiology_residual')
end
set(panels, 'YGrid', 'on', 'XTickLabel', [])
panels = [panels coverage];
if has_restarts
    for ax = panels
        xline(ax,[r.flat_start_sec; r.flat_end_sec]/unit,'--','Color',[0.01 0.47 0.47], ...
            'LineWidth',1.6,'Tag','edf_flatline_limit','HandleVisibility','off')
    end
end
if leading
    for ax = panels
        xline(ax,trigger_residuals.time_sec(end)/unit,'--','Color',ink, ...
            'LineWidth',1.5,'HandleVisibility','off')
    end
end
if restricted
    for edge = usable_sec(usable_sec > 0 & usable_sec < duration_sec)
        for ax = panels
            xline(ax,edge/unit,':','Color',[0.72 0.20 0.07], ...
                'LineWidth',1.5,'HandleVisibility','off')
        end
    end
end
set(panels, 'XGrid', 'on', 'FontSize', 11, 'Box', 'off')
linkaxes(panels, 'x')
xlim(delay, span)
end
