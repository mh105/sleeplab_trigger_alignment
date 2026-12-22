function [segments, residuals, mode, eeg, edf, match_plot, drift_plot] = ...
    align_trigger_clocks(eeg, edf, plot_checks)
%ALIGN_TRIGGER_CLOCKS Choose by observed coverage, never by catching a failed match.
% Times are relative to the first task pulse in each segment. Only the
% processing bounds may extend beyond the final measured pulse pair.
if nargin < 3
    plot_checks = false;
end
h = double(eeg.event_table.latency(:));
e = double(edf.event_table.latency(:));
assert(~isempty(h) && ~isempty(e),'align_trigger_clocks:NoPulses', ...
    'Both systems must have task triggers.')
hd_sec = (h-h(1))/eeg.Fs;
edf_sec = (e-e(1))/edf.trigger_Fs;
hd_available = (double(eeg.EEG.pnts)-h(1))/eeg.Fs;
edf_available = (numel(edf.DC_trace)-e(1))/edf.trigger_Fs;
% A short recording alone is not trigger loss. Require both recordings to
% continue for at least as long as the initial paired sequence.
early = [hd_sec(end),edf_sec(end)] <= min(hd_available,edf_available)/2;
if ~any(early)
    mode = "continuous";
    fprintf('Trigger alignment: continuous\n')
    [result,eeg,edf,match_plot] = match_triggers(eeg,edf,plot_checks);
    % A plausible run of paired intervals can cross a disconnect whose
    % EDF anchors the matcher could not establish. A global physiology
    % fit could pass using only windows outside that break.
    events = result.amplifier_interruptions;
    unresolved = find(events.resolution_status == "manual_review",1);
    if ~isempty(unresolved)
        if ~isempty(match_plot)
            close(match_plot)
        end
        error('align_trigger_clocks:UnresolvedInterruption', ...
            ['HD-EEG amplifier interruption %d at %.3f s has no reliable EDF ' ...
             'trigger alignment. Review the interruption before export.'], ...
            events.interruption_id(unresolved),(events.disconnect_latency(unresolved)-1)/eeg.Fs)
    end
    [segments,drift_plot,residuals] = extract_segments(result,eeg,edf,plot_checks);
    segments.trigger_mode = repmat(mode,height(segments),1);
    segments.last_pair_sec = segments.edf_duration_sec;
    return
end

mode = "leading";
fprintf('\n*** LEADING TRIGGER ALIGNMENT ***\n')
tol = 2 / min(eeg.Fs,edf.trigger_Fs);
assert(edf.validation_sequence_count == 1 && edf.rejected_after_validation_count == 0, ...
    'align_trigger_clocks:AmbiguousStart', ...
    'Leading alignment requires a single EDF validation and no discarded detections afterward.')
n = min(numel(h),numel(e));
eeg_elapsed_sec = hd_sec(1:n);
time_sec = edf_sec(1:n);
assert(n >= 20 && min(eeg_elapsed_sec(end),time_sec(end)) >= 900, ...
    'align_trigger_clocks:InsufficientEvidence', ...
    'Leading alignment needs at least 20 paired task pulses spanning 15 minutes.')
if early(2)
    assert(is_leading_edf_candidate(edf),'align_trigger_clocks:InvalidEDF', ...
        'The EDF opening sequence or its terminal silence cannot be verified.')
end
% The schedule repeats. Check the interval from the final validation pulse
% to the first task pulse before assigning either recording to cycle one.
gap_hd = (h(1)-eeg.validation_end_latency)/eeg.Fs;
gap_edf = (e(1)-edf.last_validation_end_latency)/edf.trigger_Fs;
assert(min(gap_hd,gap_edf)>0 && abs(gap_hd-gap_edf)<=tol, ...
    'align_trigger_clocks:AmbiguousStart', ...
    'Validation-to-task intervals disagree (HD %.6f s, EDF %.6f s).',gap_hd,gap_edf)
assert(isequal(eeg.event_table.type(1:n),edf.event_table.type(1:n)) && ...
    all(abs(diff(eeg_elapsed_sec)-diff(time_sec))<=tol), ...
    'align_trigger_clocks:Mismatch', ...
    'All opening trigger codes and intervals must agree without gaps.')
check_schedule(eeg.event_table.type,hd_sec,tol,'HD-EEG')
check_schedule(edf.event_table.type,edf_sec,tol,'EDF')
[fit,residual_sec,r2] = fit_trigger_clock(eeg_elapsed_sec,time_sec-eeg_elapsed_sec,tol,1);
residuals = {table(time_sec,eeg_elapsed_sec,residual_sec)};
d = fit(1);
c = fit(2);
% Bound projection by the last surviving task pulse within the other file.
% When both trigger streams stopped early, use the common file support.
if ~early(1)
    k = find(c+(1+d)*hd_sec <= edf_available,1,'last');
    h_end = h(k);
    e_end = e(1)+round((c+(1+d)*hd_sec(k))*edf.trigger_Fs);
elseif ~early(2)
    k = find(edf_sec <= c+(1+d)*hd_available,1,'last');
    e_end = e(k);
    h_end = h(1)+round((edf_sec(k)-c)/(1+d)*eeg.Fs);
else
    h_end = h(1)+floor(min(hd_available,(edf_available-c)/(1+d))*eeg.Fs);
    e_end = e(1)+round((c+(1+d)*(h_end-h(1))/eeg.Fs)*edf.trigger_Fs);
end
assert(isscalar(h_end) && isscalar(e_end) && h_end>h(n) && e_end>e(n) && ...
    h_end<=eeg.EEG.pnts && e_end<=numel(edf.DC_trace), ...
    'align_trigger_clocks:InvalidProjection','No valid shared processing interval beyond the measured pulses.')
segments = table(1,mode,h(1),h_end,e(1),e_end,(h_end-h(1))/eeg.Fs, ...
    (e_end-e(1))/edf.trigger_Fs,n,time_sec(end),c,d,r2,max(abs(residual_sec)), ...
    'VariableNames',{'segment_index','trigger_mode','eeg_start_sample','eeg_end_sample', ...
    'edf_start_sample','edf_end_sample','eeg_duration_sec','edf_duration_sec', ...
    'trigger_count','last_pair_sec','trigger_intercept_sec','trigger_drift_sec_per_sec', ...
    'clock_drift_r_squared','clock_drift_max_abs_residual_sec'});
fprintf(['%d paired pulses over %.2f min (HD %d, EDF %d total). Validation gap difference %+.2f ms.\n' ...
    'Trigger slope %+.3f ppm, maximum residual %.2f ms. Extrapolating %.2f min beyond the last pair.\n' ...
    'Full physiological coverage and interruption checks required before export.\n'], ...
    n,time_sec(end)/60,numel(h),numel(e),1000*(gap_hd-gap_edf),1e6*d, ...
    1000*max(abs(residual_sec)),(segments.edf_duration_sec-time_sec(end))/60)
match_plot = gobjects(0);
drift_plot = gobjects(0);
if plot_checks
    [match_plot,drift_plot] = leading_plots(hd_sec,edf_sec,segments,residuals{1});
end
end

function check_schedule(types,t,tol,system)
% With only one remaining stream we cannot re-lock around a missing pulse.
% Audit the schedule on that stream too, including after the last pair.
dt = diff(t);
boundary = mod((0:numel(t)-1)',50)<4;
assert(isequal(types=="64",boundary) && all(dt>0 & dt<=120) && ...
    all(abs(dt(1:3)-1)<0.25) && all(abs(dt(51:end)-dt(1:end-50))<=tol), ...
    'align_trigger_clocks:BrokenSchedule', ...
    'Unexpected %s trigger timing or cycle structure. Review before extrapolating.',system)
end

function [hm,hd] = leading_plots(x,y,s,r)
hm = figure('Color','w');
tiledlayout(hm,2,1)
nexttile
plot(x/3600,ones(size(x)),'|',y/3600,zeros(size(y)),'|','MarkerSize',16)
yticks([0 1]); yticklabels({'EDF','HD-EEG'}); ylim([-0.5 1.5])
xline(s.last_pair_sec/3600,'--','Last measured pair', ...
    'LabelOrientation','horizontal','LabelVerticalAlignment','middle')
xlabel('Hours from each first task pulse')
title(sprintf('LEADING   |   %d pairs observed   |   %.2f hours extrapolated', ...
    s.trigger_count,(s.edf_duration_sec-s.last_pair_sec)/3600))
nexttile
plot(r.time_sec(2:end)/60,1000*diff(r.time_sec-r.eeg_elapsed_sec),'o-')
xlabel('Minutes from first EDF task pulse'); ylabel('EDF minus HD interval (ms)')
title('Opening interval differences')
hd = figure('Color','w');
tiledlayout(hd,2,1)
for panel = 1:2
    nexttile
    plot(r.eeg_elapsed_sec/60,1000*(r.time_sec-r.eeg_elapsed_sec),'o')
    hold on
    fit = @(t) 1000*(s.trigger_intercept_sec+s.trigger_drift_sec_per_sec*t);
    span = [0 r.eeg_elapsed_sec(end)];
    plot(span/60,fit(span),'-','LineWidth',1.5)
    if panel == 1
        title(sprintf('Measured pairs only   |   Fitted trigger drift %+.3f ppm', ...
            1e6*s.trigger_drift_sec_per_sec))
    else
        span = [span(end) s.eeg_duration_sec];
        plot(span/60,fit(span),'--','LineWidth',1.5)
        title('LEADING   |   Dashed portion extrapolated without paired triggers')
    end
    ylabel('EDF minus HD elapsed (ms)'); xlabel('Minutes from first HD task pulse')
    grid on
end
end
