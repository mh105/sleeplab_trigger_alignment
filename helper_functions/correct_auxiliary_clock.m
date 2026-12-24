function [segments,residuals,outages] = correct_auxiliary_clock(raw,pulses,eeg,edf,outages)
%CORRECT_AUXILIARY_CLOCK Recover continuous HD support across isolated DC outages.
% RAW and PULSES are the original matched runs and residual tables. A shared
% trigger slope with a separate intercept per run isolates the DC steps.
% Elapsed EDF times and placement bounds always use the original samples.
% No physiological measurements enter the clock estimate.

segments = raw;
residuals = pulses;
if isempty(outages), return, end
n = height(raw);
left = outages.before_segment;
assert(all(raw.trigger_mode=="continuous") && all(diff(left)>0) && ...
    all(left>=1 & left<n & outages.after_segment==left+1), ...
    'correct_auxiliary_clock:InvalidGap','Expected distinct gaps between adjacent continuous-mode runs.')
tol = 2/min(eeg.Fs,edf.trigger_Fs);
origin = raw.edf_start_sample(1);
start = (raw.edf_start_sample-origin)/edf.trigger_Fs;
stop = (raw.edf_end_sample-origin)/edf.trigger_Fs;
outages.gap_start_sec = stop(left);
outages.gap_end_sec = start(left+1);
outages.hd_gap_sec = (raw.eeg_start_sample(left+1)-raw.eeg_end_sample(left))/eeg.Fs;
outages.missing_pulses = zeros(height(outages),1);
for k=1:height(outages)
    s = left(k);
    outages.missing_pulses(k) = check_gap(raw(s,:),raw(s+1,:),eeg,edf,outages(k,:),tol);
end

% Merge only verified joins. Carry the cumulative DC correction into any
% later independent HD segments without extending their original bounds.
first = setdiff((1:n)',left+1);
last = [first(2:end)-1;n];
segments = raw(first,:);
segments.segment_index = (1:numel(first))';
residuals = pulses(first);
outages.segment = zeros(height(outages),1);
outages.shift_sec = outages.segment;
outages.cumulative_shift_sec = outages.segment;
outages.pulse_sec = cell(height(outages),1);
outages.pulse_error_sec = outages.pulse_sec;
carry = 0;
for s=1:numel(first)
    rows = first(s):last(s);
    if numel(rows)==1
        segments.trigger_intercept_sec(s) = raw.trigger_intercept_sec(rows)-carry;
        residuals{s}.auxiliary_shift_sec = repmat(carry,height(residuals{s}),1);
        continue
    end
    run = raw(rows,:);
    % Keep the event coordinates measured by each device. Center each run
    % separately so a DC step cannot bias the estimated rate.
    pairs = vertcat(pulses{rows});
    id = repelem((1:numel(rows))',run.trigger_count);
    h = pairs.eeg_elapsed_sec + (run.eeg_start_sample(id)-run.eeg_start_sample(1))/eeg.Fs;
    t = pairs.time_sec + (run.edf_start_sample(id)-run.edf_start_sample(1))/edf.trigger_Fs;
    elapsed = t-h;
    mean_h = accumarray(id,h,[],@mean);
    mean_delta = accumarray(id,elapsed,[],@mean);
    slope = (h-mean_h(id)) \ (elapsed-mean_delta(id));
    intercepts = mean_delta-slope*mean_h;
    shifts = carry + intercepts-intercepts(1);
    [fit,err,r2] = fit_trigger_clock(h,elapsed-shifts(id),tol,s);
    assert(all(isfinite(fit)) && 1+fit(1)>0 && all(isfinite(err)), ...
        'correct_auxiliary_clock:InvalidFit','Invalid corrected trigger clock.')
    residuals{s} = table(t,h,err,shifts(id),'VariableNames', ...
        {'time_sec','eeg_elapsed_sec','residual_sec','auxiliary_shift_sec'});

    for j=1:numel(rows)-1
        k = find(left==rows(j));
        delta = shifts(j+1)-shifts(j);
        gap = outages.gap_end_sec(k)-outages.gap_start_sec(k);
        % The bracketing interval includes residuals from both pulses.
        assert(abs(delta)<outages.flat_end_sec(k)-outages.flat_start_sec(k) && ...
            abs(gap-(1+slope)*outages.hd_gap_sec(k)-delta)<=2*tol, ...
            'correct_auxiliary_clock:InconsistentStep', ...
            'Fitted auxiliary step after run %d disagrees with the bracketing triggers or outage duration.',rows(j))
        outages.segment(k) = s;
        outages.shift_sec(k) = delta;
        outages.cumulative_shift_sec(k) = shifts(j+1);
        adjacent = id==j | id==j+1;
        outages.pulse_sec{k} = start(rows(1))+t(adjacent);
        outages.pulse_error_sec{k} = elapsed(adjacent)-slope*h(adjacent)-intercepts(j);
    end
    carry = shifts(end);
    for field = ["end_eeg_chunk","end_edf_chunk","end_interval","eeg_end_sample","edf_end_sample"]
        segments.(field)(s) = run.(field)(end);
    end
    segments.trigger_count(s) = height(pairs);
    segments.eeg_duration_sec(s) = h(end);
    segments.edf_duration_sec(s) = t(end);
    segments.last_pair_sec(s) = t(end);
    segments.edf_minus_eeg_sec(s) = elapsed(end);
    segments.trigger_drift_sec_per_sec(s) = fit(1);
    segments.trigger_intercept_sec(s) = fit(2);
    segments.clock_drift_r_squared(s) = r2;
    segments.clock_drift_max_abs_residual_sec(s) = max(abs(err));
end
end

function count = check_gap(a,b,eeg,edf,r,tol)
% A DC flatline does not explain an HD interruption, a broken HD schedule
% or a second, unexplained loss of pulses outside the flatline.
id = 'correct_auxiliary_clock:UncertainGap';
lo = a.eeg_end_sample;
hi = b.eeg_start_sample;
amp = eeg.amplifier_interruptions;
assert(isempty(amp) || ~any(amp.disconnect_latency<=hi & ...
    (~isfinite(amp.reconnect_latency) | amp.reconnect_latency>=lo)), ...
    'correct_auxiliary_clock:AmplifierInterruption', ...
    'An HD amplifier interruption overlaps the auxiliary outage after run %d.',a.segment_index)
assert(min(a.trigger_count,b.trigger_count)>=3 && lo<hi && ...
    r.gap_start_sec<r.flat_start_sec && r.flat_start_sec<r.flat_end_sec && ...
    r.flat_end_sec<r.gap_end_sec && ...
    ~any(edf.event_table.latency>a.edf_end_sample & edf.event_table.latency<b.edf_start_sample), ...
    id,'Uncertain paired trigger bounds around the outage after run %d.',a.segment_index)
hd = eeg.event_table(eeg.event_table.latency>=lo & eeg.event_table.latency<=hi,:);
cycle = eeg.canonical_cycle;
count = height(hd)-2;
phase = mod(a.end_interval+(0:height(hd)-1)',height(cycle))+1;
assert(count>=0 && hd.latency(1)==lo && hd.latency(end)==hi && phase(end)==b.start_interval && ...
    all(string(hd.type)==string(cycle.type(phase))) && ...
    all(abs(diff(double(hd.latency))/eeg.Fs-cycle.interval_to_next_sec(phase(1:end-1)))<=tol), ...
    id,'HD pulse codes or intervals do not follow the schedule across the gap after run %d.',a.segment_index)
% Every unmatched pulse must land inside the outage when projected from
% either measured side. Never insert a fabricated pair into the clock fit.
latency = double(hd.latency(2:end-1));
from_left = r.gap_start_sec+a.trigger_intercept_sec-a.edf_duration_sec + ...
    (1+a.trigger_drift_sec_per_sec)*(latency-a.eeg_start_sample)/eeg.Fs;
from_right = r.gap_end_sec+b.trigger_intercept_sec + ...
    (1+b.trigger_drift_sec_per_sec)*(latency-b.eeg_start_sample)/eeg.Fs;
predicted = [from_left;from_right];
assert(all(predicted>=r.flat_start_sec-tol & predicted<=r.flat_end_sec+tol), ...
    id,'An unmatched HD pulse falls outside the auxiliary outage after run %d.',a.segment_index)
end
