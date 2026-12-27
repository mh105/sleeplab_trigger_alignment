function h = plot_recording_physiology(windows, timing, segments, after, failure, ecg_checks)
%PLOT_RECORDING_PHYSIOLOGY Show the common fit and its verification on EDF time.
% Window times and segment starts are relative to the first matched EDF
% trigger. AFTER stores the measured residuals of the actual resampled data.
% Pass [] for unavailable results so a failed run still shows its evidence.

[pairs,names,colors] = plot_physiology_pairs();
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
has_position = has_fit && isfield(timing,'ecg_position') && ~isempty(timing.ecg_position) && ...
    ~isempty(timing.ecg_position.windows) && any(isfinite(timing.ecg_position.windows.code));
scores = table();
if has_fit && timing.reference~="ECG"
    if isfield(timing,'secondary_ecg') && ~isempty(timing.secondary_ecg)
        scores = timing.secondary_ecg.windows;
        role = "Used for validation";
    elseif isfield(timing,'ecg_diagnostic') && ~isempty(timing.ecg_diagnostic)
        scores = timing.ecg_diagnostic.windows;
        role = "Diagnostic only";
    end
end
has_scores = ~isempty(scores) && any(isfinite(scores.expected_sec));
h = figure('Color','w','Name','Recording-wide physiological timing');
layout = tiledlayout(h,2+has_fit+has_position+has_delivery+has_scores,1,'TileSpacing','compact','Padding','compact');
heading = "Recording-wide timing";
if has_fit
    heading = heading + sprintf('  |  Reference %s  |  First trigger %+.2f ms  |  Drift %+.3f ppm', ...
        names(pairs == timing.reference),1000*timing.offset_sec,1e6*timing.drift_sec_per_sec);
end
if has_restarts
    r = timing.restarts;
    heading = [heading; edf_restart_heading(r)];
end
if has_fit && isfield(timing,'ecg_calibration')
    c = timing.ecg_calibration;
    if c.adjustment_ms~=0
        heading = [heading; string(sprintf('ECG advance %+.2f ms   |   %s adjustment %+.2f ms   |   %d blocks', ...
            c.original_ms,c.source,c.adjustment_ms,c.blocks))];
    else
        heading = [heading; "ECG offset unchanged   |   " + c.reason];
    end
end
if nargin>=6 && ~isempty(ecg_checks) && all(ecg_checks.supported)
    heading = [heading; "WARNING   |   Unstable ECG polarity   |   Mastoid and EOG support the correction at " + ...
        height(ecg_checks) + " disputed times"];
end
if ~isempty(failure) || (has_fit && isfield(timing,'review_required') && timing.review_required)
    if ~isempty(failure) && ~(has_fit && isfield(timing,'review_id') && failure.identifier==timing.review_id)
        issue = "REJECTED   |   " + failure.message;
    else
        issue = "REVIEW REQUIRED   |   " + timing.review_reason;
    end
    issue = regexprep(issue,'\s+',' ');
    if strlength(issue)>90
        cut = find(char(extractBefore(issue,91))==' ',1,'last');
        if isempty(cut), cut = 90; end
        issue = [extractBefore(issue,cut); strip(extractAfter(issue,cut-1))];
        if strlength(issue(2))>90
            issue(2) = extractBefore(issue(2),88) + "...";
        end
    end
    heading = [heading; issue];
end
title(layout,heading,'Color',ink,'Interpreter','none','FontSize',15)

delay = nexttile(layout);
hold(delay,'on')
if has_fit && isfield(timing,'sustained') && ~isempty(timing.sustained)
    for k = 1:height(timing.sustained)
        z = timing.sustained(k,:);
        xline(delay,z.start_sec/unit,'--',sprintf('Sustained %+.1f ms',z.change_ms), ...
            'Color',amber,'HandleVisibility','off');
        xline(delay,z.end_sec/unit,'--','Color',amber,'HandleVisibility','off');
    end
end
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
if has_position
    panels = [panels position_panel(nexttile(layout),timing,unit,ink)];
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
if has_scores
    panels = [panels ecg_comparison(nexttile(layout),scores,after,role,unit,ink,colors(pairs=="ECG",:))];
end

coverage = nexttile(layout);
hold(coverage,'on')
coverage.Tag = 'recording_coverage';
plot_physiology_coverage(coverage,windows,timing,unit,true)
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
    if ~any(keep)
        continue
    end
    t = windows.time_sec(keep);
    y = windows.delay_sec(keep);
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

% Split the strip at clinical outages without inventing trigger boundaries.
% Label each trigger segment once, on its longest uninterrupted stretch.
for s = 1:height(segments)
    color = ink;
    if ~supported(s)
        color = amber;
    end
    spans = [start(s) stop(s)];
    if has_restarts
        [~,spans] = fit_times(timing,spans);
    end
    [width,longest] = max(diff(spans,1,2));
    for j = 1:size(spans,1)
        x = spans(j,:)/unit;
        patch(coverage,x([1 2 2 1]),[-0.34 -0.34 0.34 0.34],color, ...
            'EdgeColor','none','Tag','segment_strip')
        if j==longest && width > 0.02*stop(end)
            text(coverage,mean(x),0,num2str(s),'Color','w','HorizontalAlignment','center')
        end
    end
end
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
if ~isempty(transition) && ~isempty(cuts)
    title(delay,'HD delay   |   Purple marks the last trigger pair   |   Red marks the limits of physiological checks')
elseif ~isempty(transition)
    title(delay,'Delay after trigger alignment   |   Purple dashes mark the last measured trigger pair')
elseif ~isempty(cuts)
    title(delay,'Delay after trigger alignment   |   Red dashes mark the limits of physiological checks')
end
set(panels,'FontSize',11,'Box','off')
linkaxes(panels,'x')
xlim(delay,[0 stop(end)/unit])
end

function ax = ecg_comparison(ax,w,after,role,unit,ink,orange)
% Keep the raw measurement in the score wherever no bias was established.
% The final figure uses the actual confirmed ECG on the original grid.
stage = "before resampling";
if ~isempty(after)
    stage = "after resampling";
    beats = after(after.pair=="ECG" & after.status=="accepted",:);
    [keep,i] = ismember([w.segment w.time_sec],[beats.segment beats.time_sec],'rows');
    w = w(keep,:);
    w.residual_sec = beats.delay_sec(i(keep));
end
ax.Tag = 'recording_ecg_comparison';
hold(ax,'on')
yline(ax,0,'Color',ink,'HandleVisibility','off')
ylabel(ax,'Residual (ms)')
if isempty(w)
    title(ax,"No confirmed ECG windows " + stage)
    return
end
t = w.time_sec/unit;
known = isfinite(w.expected_sec);
raw = 1000*w.residual_sec;
scored = raw;
scored(known) = raw(known)-1000*w.expected_sec(known);
plot(ax,t(known),raw(known),'.','Color',orange,'MarkerSize',9,'DisplayName','Raw ECG')
plot(ax,t(known),scored(known),'.','Color',ink,'MarkerSize',9,'DisplayName','Bias-corrected ECG')
if any(~known)
    plot(ax,t(~known),raw(~known),'x','Color',[.44 .47 .50],'MarkerSize',4, ...
        'DisplayName','Raw only (no prediction)')
end
errors = sort(abs([raw scored]),1);
p95 = errors(ceil(.95*height(w)),:);
title(ax,sprintf('ECG %s   |   %s   |   Bias estimated for %d/%d windows   |   Absolute p95 %.2f to %.2f ms', ...
    stage,role,nnz(known),height(w),p95))
legend(ax,'Location','northoutside','Orientation','horizontal','Box','off','AutoUpdate','off')
end

function ax = position_panel(ax,timing,unit,ink)
% Display the original observations against the final clock. Distinguish
% a refit of corrected measurements from predictions for validation alone.
info = timing.ecg_position;
w = info.windows;
y = 1000*w.residual_sec;
if isfield(timing,'ecg_calibration')
    y = y-timing.ecg_calibration.adjustment_ms;
end
ax.Tag = 'recording_ecg_position';
hold(ax,'on')
yline(ax,0,'Color',ink,'HandleVisibility','off')
codes = unique(w.code(isfinite(w.code)));
colors = lines(numel(codes));
for k = 1:numel(codes)
    use = w.code==codes(k);
    plot(ax,w.time_sec(use)/unit,y(use),'.','Color',colors(k,:),'MarkerSize',10, ...
        'DisplayName',sprintf('Position %g',codes(k)))
end
unknown = ~isfinite(w.code);
if any(unknown)
    plot(ax,w.time_sec(unknown)/unit,y(unknown),'o','Color',[.45 .48 .50], ...
        'MarkerSize',3,'DisplayName','Unknown or changing')
end
role = "Diagnostic only";
predicted = isfinite(w.expected_sec);
if (info.active || isfield(timing,'secondary_ecg')) && any(predicted)
    % Individual markers prevent a line from bridging unsupported periods.
    plot(ax,w.time_sec(predicted)/unit,1000*w.expected_sec(predicted),'+', ...
        'Color',ink,'MarkerSize',4,'DisplayName','Expected ECG bias')
    role = "Validation only";
    if isfield(info,'refit') && info.refit
        role = "ECG measurements corrected before fitting";
    end
end
sensitivity = "Within-position drift unavailable";
if isfinite(info.drift_difference_sec)
    sensitivity = sprintf('Within-position drift difference over usable time %+.2f ms', ...
        1000*info.drift_difference_sec);
end
title(ax,"ECG residual by position   |   " + role + "   |   " + sensitivity)
ylabel(ax,'Residual (ms)')
legend(ax,'Location','northoutside','Orientation','horizontal','Box','off','AutoUpdate','off')
end
