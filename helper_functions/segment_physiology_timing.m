function local = segment_physiology_timing(fit,clock,intervals)
%SEGMENT_PHYSIOLOGY_TIMING Express the recording model at each first paired pulse.
% hd_sample_map composes these parameters with the local trigger fit once.
local = repmat(struct('reference',fit.reference,'offset_sec',fit.offset_sec, ...
    'drift_sec_per_sec',fit.drift_sec_per_sec,'usable_sec',[]),numel(clock.start_sec),1);
has_restarts = isfield(fit,'restarts') && ~isempty(fit.restarts);
if has_restarts
    r = fit.restarts;
    within = r.before_segment==r.after_segment;
    starts = clock.start_sec(:);
    assert(all(starts(r.after_segment(~within))==r.gap_end_sec(~within)), ...
        'segment_physiology_timing:RestartBoundary', ...
        'A shift between trigger segments must begin at the next paired pulse.')
    fields = {'flat_start_sec','flat_end_sec','gap_start_sec','gap_end_sec'};
end
for s = 1:numel(local)
    local(s).offset_sec = fit.offset_sec + fit.drift_sec_per_sec*clock.start_sec(s);
    if has_restarts
        % Earlier steps, including those between trigger segments, have
        % already accumulated at this segment's first paired pulse.
        local(s).offset_sec = local(s).offset_sec + sum(r.shift_sec(r.before_segment<s));
        if any(within)
            current = r(within & r.before_segment==s,:);
            if ~isempty(current)
                current{:,fields} = current{:,fields} - starts(s);
            end
            local(s).restarts = current;
        end
    end
    local(s).usable_sec = intervals(s,:);
    if isfield(fit,'zones') && ~isempty(fit.zones)
        % Keep earlier ramps. Their accumulated delays still apply after
        % a trigger restart, on the same elapsed EDF clock.
        local(s).zones = fit.zones;
        local(s).zones(:,1:2) = fit.zones(:,1:2) - clock.start_sec(s);
    end
end
end
