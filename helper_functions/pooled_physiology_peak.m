function [delay,r,ratio] = pooled_physiology_peak(w,rows,fs)
%POOLED_PHYSIOLOGY_PEAK Full-lag pooled Pearson peak, delay in milliseconds.
% Full search first. Never restrict the maximization to the expected lag.
delay = NaN;
r = NaN;
ratio = NaN;
n = sum(w.n(rows));
sx = sum(w.sx(rows,:),1);
sy = sum(w.sy(rows));
ex = sum(w.sxx(rows,:),1)-sx.^2/n;
ey = sum(w.syy(rows))-sy^2/n;
if any(ex<=0) || ey<=0, return, end
curve = (sum(w.sxy(rows,:),1)-sx*sy/n)./sqrt(ex*ey);
if any(~isfinite(curve)), return, end
mag = abs(curve);
[amplitude,i] = max(mag);
if amplitude==0 || i==1 || i==numel(mag), return, end
r = curve(i);
dist = abs((1:numel(mag))-i)/fs;
ratio = amplitude/max(mag(dist>0.15));
local = find(mag(2:end-1)>=mag(1:end-2) & mag(2:end-1)>mag(3:end))+1;
near = local(dist(local)>0.015 & dist(local)<=0.15);
if ratio<1.5 || any(mag(near)>=0.9*amplitude), return, end
delta = (mag(i+1)-mag(i-1))/(2*max(eps,2*amplitude-mag(i-1)-mag(i+1)));
delay = 1000*(i-(numel(mag)+1)/2+delta)/fs;
end
