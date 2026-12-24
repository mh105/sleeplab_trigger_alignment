function local = segment_physiology_timing(fit,clock,intervals)
%SEGMENT_PHYSIOLOGY_TIMING Express the recording model at each first paired pulse.
% hd_sample_map composes these parameters with the local trigger fit once.
local = repmat(struct('reference',fit.reference,'offset_sec',fit.offset_sec, ...
    'drift_sec_per_sec',fit.drift_sec_per_sec,'usable_sec',[]),numel(clock.start_sec),1);
for s = 1:numel(local)
    local(s).offset_sec = fit.offset_sec + fit.drift_sec_per_sec*clock.start_sec(s);
    % Each step starts at a segment boundary and is constant throughout
    % the segment. Fold it into the affine map once, before resampling.
    if isfield(fit,'restarts') && ~isempty(fit.restarts)
        r = fit.restarts;
        assert(all(clock.start_sec(r.after_segment)==r.gap_end_sec), ...
            'segment_physiology_timing:RestartBoundary','A restart must begin at a paired pulse.')
        local(s).offset_sec = local(s).offset_sec + sum(r.shift_sec(r.after_segment<=s));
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
