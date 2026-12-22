function [signalCell, trigger_Fs, label] = auto_trig_channel( ...
    header, signalHeader_all, signalCell_all)
%AUTO_TRIG_CHANNEL Find the unique EDF signal with a plausible trigger stream.
%   Pass the three outputs of SleepEEG_loadedf(fn_edf). SIGNALCELL contains
%   one working trace on the TcPPG scale, at the source's native TRIGGER_FS.
%   The original EDF signals and headers remain in their physical units.
%   A validated leading stream may end before a cycle repeats. Step 4
%   must also confirm its timing against the HD-EEG trigger events.

duration = header.data_record_duration;
assert(isscalar(duration) && isfinite(duration) && duration > 0 && ...
    numel(signalHeader_all) == numel(signalCell_all), ...
    'auto_trig_channel:InvalidEDF', ...
    'Expected a positive EDF record duration and one trace per signal header.')

candidates = strings(numel(signalHeader_all), 1);
for i = 1:numel(signalHeader_all)
    channel = signalHeader_all(i);
    if strcmpi(channel.signal_labels, 'EDF Annotations')
        continue
    end

    % A 50 ms pulse needs at least three samples for the joined 63/64
    % decoder. Each trigger sample must map exactly to the 256 Hz scalp grid.
    Fs = channel.samples_in_record / duration;
    if ~isscalar(Fs) || ~isfinite(Fs) || Fs < 64 || Fs > 256 || ...
            256 / Fs ~= round(256 / Fs)
        continue
    end
    lo = channel.physical_min;
    hi = channel.physical_max;
    if ~isscalar(lo) || ~isscalar(hi) || ~isfinite(lo) || ~isfinite(hi) || hi == lo
        continue
    end

    % Invert the loader's linear calibration and use the same fraction
    % of full scale in [-100, 100]. Never fit the observed signal extrema.
    trace = double(signalCell_all{i}(:));
    if lo ~= -100 || hi ~= 100
        trace = (trace - lo) ./ (hi - lo) .* 200 - 100;
    end
    if ~has_trigger_stream(trace, Fs)
        continue
    end

    label = channel.signal_labels;
    trigger_Fs = Fs;
    signalCell = {trace};
    candidates(i) = sprintf( ...
        '#%d "%s" (%g Hz, physical range [%g, %g])', i, label, Fs, lo, hi);
end

candidates = candidates(candidates ~= "");
if isempty(candidates)
    error('auto_trig_channel:NoMatch', ...
        ['No EDF signal with a repeated 50-trigger cycle or a validated leading stream was found. ' ...
         'Auto requires at least 64 Hz and an integer 256 Hz scalp-to-trigger ratio.'])
elseif numel(candidates) > 1
    error('auto_trig_channel:AmbiguousMatch', ...
        'Multiple EDF signals have plausible trigger streams: %s.', ...
        strjoin(candidates, ', '))
end
fprintf('Auto selected EDF trigger %s. Working scale is [-100, 100].\n', ...
    candidates(1));
end

function found = has_trigger_stream(trace, Fs)
found = false;
if isempty(trace) || any(~isfinite(trace)) || max(trace) < 42
    return
end

% Physiological traces can cross the threshold millions of times. For
% dense traces look for a step from baseline into a stable 64 plateau
% before doing per-pulse work. This still admits noisy pre-validation data.
active = trace > 1;
if nnz(~active(1:end-1) & active(2:end)) > max(1000, numel(trace) / Fs)
    high = trace >= 42 & trace <= 43;
    plateaus = high(2:end-2) & high(3:end-1) & high(4:end);
    if ~any(plateaus)
        return
    end
    active = edf_trigger_activity(trace, Fs);
    if ~any(~active(1:end-3) & plateaus)
        return
    end
end

try
    decoded = extract_edf_triggers(struct('DC_trace',trace,'trigger_Fs',Fs), false);
    % As in match_triggers, only cycles after the last validation count.
    first = decoded.pre_authoritative_validation_event_count + 1;
    events = decoded.event_table(first:end, :);
    % Two bounded 50-trigger cycles need at least three four-64 boundaries.
    if height(events) < 104 || nnz(events.type == "64") < 12
        found = is_leading_edf_candidate(decoded);
        return
    end
    cycle = extract_canonical_cycle(events, Fs, 2 / Fs);
    found = height(cycle) == 50;
catch exception
    % Reject waveform mismatches only. Surface unexpected decoder errors.
    if ~ismember(exception.identifier, { ...
            'extract_edf_triggers:UnexpectedType', ...
            'extract_edf_triggers:InvalidBoundary', ...
            'extract_canonical_cycle:NoRepeatedCycle', ...
            'extract_canonical_cycle:AmbiguousCanonicalCycle'})
        rethrow(exception)
    end
end
end
