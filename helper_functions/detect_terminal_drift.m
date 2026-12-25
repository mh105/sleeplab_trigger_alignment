function candidate = detect_terminal_drift(windows,interval,polarity)
%DETECT_TERMINAL_DRIFT Screen the final uninterrupted interval for a bend.
% A transient change has an ordinary slope again at the end. Require a
% sustained difference between the early and late rates before requesting
% dense measurements. This screen alone never authorizes a correction.
candidate = [];
[pairs,priority] = physiology_pairs();
for pair = pairs(priority)
    w = windows(windows.status=="accepted" & windows.pair==pair & ...
        windows.time_sec>=interval(1) & windows.time_sec<=interval(2),:);
    if pair=="ECG"
        if polarity==0, continue, end
        w = w(sign(w.peak_r)==polarity,:);
    end
    if height(w)<20 || abs(mean(sign(w.peak_r)))<.8, continue, end
    t = w.time_sec;
    y = w.delay_sec;
    stop = interval(2);
    if stop-t(end)>480, continue, end
    % Keep well explained clocks on the ordinary path. An accumulated
    % extra delay can look large even when one line fits the observations.
    line = polyfit(t,y,1);
    errors = y-polyval(line,t);
    p95 = sort(abs(errors));
    if p95(ceil(.95*numel(t)))<=.015 && ...
            abs(median(errors(t>=t(end)-.1*(t(end)-t(1)))))<=.010
        continue
    end
    timing = terminal_hinge(t,y,stop);
    z = timing.zones;
    u = z(1);
    left = t<u;
    if nnz(left)<8 || nnz(~left)<8 || min(u-t(1),stop-u)<300, continue, end
    rate = z(3)/(stop-u);
    residual = y-physiology_delay(timing,t);
    % Exclude near-linear clocks and isolated late peaks. On a clock with a
    % single earlier jump the late slopes should not support this change.
    noise = median(abs(residual-median(residual)));
    if abs(rate)*min(stop-u,u-t(1))<max(.015,6*noise), continue, end
    head = t<=(t(1)+u)/2;
    tail = t>=(u+stop)/2;
    if min(nnz(head),nnz(tail))<4, continue, end
    early = local_rate(t(head),y(head));
    late = local_rate(t(tail),y(tail));
    if (late-early)*sign(rate)<.5*abs(rate), continue, end
    candidate = struct('pair',pair,'clock',timing,'interval_sec', ...
        [max(interval(1),u-min(3000,stop-u)) stop],'coarse',w);
    return
end
end

function rate = local_rate(t,y)
% Compare well separated samples without constructing a pairwise matrix.
n = floor(numel(t)/2);
rate = median((y(end-n+1:end)-y(1:n))./(t(end-n+1:end)-t(1:n)));
end
