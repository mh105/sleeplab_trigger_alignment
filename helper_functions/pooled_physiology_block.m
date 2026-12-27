function b = pooled_physiology_block(w,rows,fs)
%POOLED_PHYSIOLOGY_BLOCK Measure a pooled peak and its two chronological halves.
b = struct('start_sec',w.time_sec(rows(1)),'end_sec',w.time_sec(rows(end)), ...
    'windows',numel(rows),'retained_sec',sum(w.n(rows))/fs,'peak_r',NaN, ...
    'ratio',NaN,'delay_ms',NaN,'early_ms',NaN,'late_ms',NaN,'status',"sparse");
if numel(rows)<4, return, end
b.status = "unresolved";
[b.delay_ms,b.peak_r,b.ratio] = pooled_physiology_peak(w,rows,fs);
if ~isfinite(b.delay_ms) || b.ratio<2, return, end
split = ceil(numel(rows)/2);
[b.early_ms,early] = pooled_physiology_peak(w,rows(1:split),fs);
[b.late_ms,late] = pooled_physiology_peak(w,rows(split+1:end),fs);
delays = [b.early_ms b.delay_ms b.late_ms];
if any(~isfinite(delays)) || range(delays)>10 || ...
        any(sign([early late])~=sign(b.peak_r))
    return
end
if all(abs(delays)<=15)
    b.status = "confirmed";
elseif abs(b.delay_ms)>15
    b.status = "conflict";
end
end
