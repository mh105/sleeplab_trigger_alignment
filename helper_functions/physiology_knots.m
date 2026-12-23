function t = physiology_knots(timing,interval)
%PHYSIOLOGY_KNOTS EDF interval endpoints and every interior slope change.
t = interval;
if isfield(timing,'zones') && ~isempty(timing.zones)
    edges = timing.zones(:,1:2);
    inner = edges(edges>interval(1) & edges<interval(2));
    t = unique([interval(:); inner(:)])';
end
end
