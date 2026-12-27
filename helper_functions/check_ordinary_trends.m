function check_ordinary_trends(windows,fit)
%CHECK_ORDINARY_TRENDS Check the reference residuals between fitted ramps.
% Supply the measurements actually used to fit the clock.
w = windows(windows.status=="accepted" & windows.pair==fit.reference,:);
w.delay_sec = w.delay_sec - physiology_delay(fit,w.time_sec);
breaks = fit.zones(:,1:2);
if isfield(fit,'restarts')
    breaks = sortrows([breaks; fit.restarts.gap_start_sec fit.restarts.gap_end_sec]);
end
starts = [fit.usable_sec(1);breaks(:,2)];
stops = [breaks(:,1);fit.usable_sec(2)];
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
