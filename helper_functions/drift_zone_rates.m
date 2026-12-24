function check = drift_zone_rates(t,y,width_sec,zone,ordinary_rate)
%DRIFT_ZONE_RATES Measure extra drift directly in five overlapping windows.
% Use accepted observations of one signal. Require the whole observation
% inside the zone, then assign it to half-zone windows by its center.
check = struct('status',"insufficient coverage",'ppm',nan(1,5), ...
    'count',zeros(1,5),'ratio',NaN);
span = zone(2)-zone(1);
if ~all(isfinite([zone ordinary_rate])) || span<=0, return, end
t = t(:)-zone(1);
y = y(:)-ordinary_rate*t;
interior = t>=width_sec/2 & t<=span-width_sec/2 & isfinite(y);
width = span/2;
for k = 1:5
    start = (k-1)*span/8;
    use = interior & t>=start & t<=start+width;
    x = t(use)-start;
    check.count(k) = numel(x);
    if numel(x)<5 || x(1)>width/4 || x(end)<3*width/4 || max(diff(x))>0.45*width
        continue
    end
    z = y(use);
    [i,j] = find(triu(true(numel(x)),1));
    check.ppm(k) = 1e6*median((z(j)-z(i))./(x(j)-x(i)));
end
if span<30
    check.status = "shorter than 30 s";
elseif all(isfinite(check.ppm))
    if any(check.ppm*sign(zone(3))<=0)
        check.status = "inconsistent direction";
    else
        check.ratio = max(abs(check.ppm))/min(abs(check.ppm));
        check.status = "consistent";
        if check.ratio>2
            check.status = "inconsistent magnitude";
        end
    end
end
end
