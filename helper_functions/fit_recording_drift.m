function [fit,probes,issue] = fit_recording_drift(windows,clock,probes,trigger_mode)
%FIT_RECORDING_DRIFT Reconcile measured changes with one ordinary EDF drift.
% Each probe belongs to one segment. Boundaries are local to that segment.
% The recording fit uses only the original, evenly spaced measurements.
% Request ISSUE to save the failed retention diagnostics before stopping.
zones = zeros(0,3);
selected = [];
for k = 1:numel(probes)
    p = probes{k};
    s = p.candidate.segment;
    if p.status=="review" && ~(nargin>=4 && trigger_mode=="continuous" && ...
            isfield(p,'allow_retention') && p.allow_retention)
        error('fit_physiology_alignment:UnresolvedChange', ...
            'Segment %d near %.1f s requires review. %s.',s,p.candidate.center_sec,p.reason)
    elseif p.status=="accepted"
        selected(end+1) = k; %#ok<AGROW>
        zones(end+1,:) = p.fit.zone+[clock.start_sec(s) clock.start_sec(s) 0]; %#ok<AGROW>
    end
end
fit = fit_physiology_alignment(windows,clock.duration_sec,[],clock.usable_sec,zones);
if ~isempty(selected)
    fit = reconcile_zones(fit,windows,clock,probes,selected,zones);
end
% Test unresolved small contrasts against the final common clock, including
% any supported changes elsewhere. Delivery is checked again in Step 6.
[probes,issue] = verify_retained_drift(probes,windows,fit);
if ~isempty(issue)
    fit = [];
    if nargout<3, throw(issue), end
end
end

function fit = reconcile_zones(fit,windows,clock,probes,selected,zones)
% Hold the independently validated knots fixed. Alternate between the
% ordinary slope from the ten bins and robust changes between flanks with
% that slope removed. Dense beats estimate increments, never bin weights.
for pass = 1:5
    previous = zones(:,3);
    for j = 1:numel(selected)
        p = probes{selected(j)};
        w = p.before(p.before.status=="accepted",:);
        u = p.fit.zone(1);
        v = p.fit.zone(2);
        % A neighboring zone may also lie inside this probe. Subtract its
        % contribution using the previous pass, independent of update order.
        other = fit;
        other.zones(j,:) = [];
        t = clock.start_sec(p.candidate.segment)+w.time_sec;
        residual = w.delay_sec-physiology_delay(other,t);
        half = p.width_sec/2;
        zones(j,3) = median(residual(w.time_sec>v+half)) - median(residual(w.time_sec<u-half));
        if abs(zones(j,3)-p.fit.zone(3))>0.005 || sign(zones(j,3))~=sign(p.fit.zone(3))
            error('fit_physiology_alignment:InconsistentRate', ...
                'The common drift changes zone %d by more than 5 ms or reverses its sign.',j)
        end
    end
    fit = fit_physiology_alignment(windows,clock.duration_sec,[],clock.usable_sec,zones);
    if max(abs(zones(:,3)-previous))<0.0001, break, end
    if pass==5
        error('fit_physiology_alignment:UnstableZones','Zone amplitudes did not stabilize within 0.1 ms.')
    end
end
fit.zone_probes = selected;
% Check the common clock against the local predictions at both boundaries.
% Also check independent stretches between changes for residual trends.
for j = 1:numel(selected)
    p = probes{selected(j)};
    knots = p.fit.zone(1:2);
    predicted = p.fit.baseline(1)+p.fit.baseline(2)*knots+[0 p.fit.zone(3)];
    if max(abs(physiology_delay(fit,zones(j,1:2))-predicted))>0.015
        error('fit_physiology_alignment:LocalDisagreement', ...
            'Zone %d disagrees with the common correction by more than 15 ms.',j)
    end
end
w = windows(windows.status=="accepted" & windows.pair==fit.reference,:);
w.delay_sec = w.delay_sec - physiology_delay(fit,w.time_sec);
starts = [clock.usable_sec(1);zones(:,2)];
stops = [zones(:,1);clock.usable_sec(2)];
for s = unique(w.segment)'
    for i = 1:numel(starts)
        use = w.segment==s & w.time_sec>=starts(i) & w.time_sec<=stops(i);
        t = w.time_sec(use);
        if numel(t)<10 || t(end)-t(1)<300 || max(diff(t))>diff(t([1 end]))/2
            continue
        end
        y = w.delay_sec(use);
        [a,b] = find(triu(true(numel(t),numel(t)),1));
        change = median((y(b)-y(a))./(t(b)-t(a)))*(t(end)-t(1));
        fprintf('  Segment %d, ordinary interval %.1f to %.1f min, residual trend %+.2f ms\n', ...
            s,t(1)/60,t(end)/60,1000*change)
        if abs(change)>0.015
            error('fit_physiology_alignment:ResidualTrend', ...
                'Ordinary drift is inconsistent across %.1f to %.1f s in segment %d.',t(1),t(end),s)
        end
    end
end
end
