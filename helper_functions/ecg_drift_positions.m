function labels = ecg_drift_positions(probes,terminal,clock,segments,edf,header,meta,signals)
%ECG_DRIFT_POSITIONS Label a whole local ECG fit on the native EDF grid.
% Each fit has just one intercept. A turn, outage or unknown code rules
% out a bias allowance throughout the fit, including nested terminal knots.
labels = struct('probe',{},'segment',{},'era',{},'code',{},'interval_sec',{},'bias_sec',{});
for k = 0:numel(probes)
    if k==0
        if isempty(terminal), continue, end
        p = terminal;
        s = p.segment;
    else
        p = probes{k};
        s = p.candidate.segment;
    end
    if p.status~="accepted" || p.pair~="ECG", continue, end
    center = table(s,mean(p.interval_sec),'VariableNames',{'segment','local_sec'});
    code = ecg_position_windows(center,segments,edf,header,meta,signals,diff(p.interval_sec));
    if ~isfinite(code), continue, end
    interval = clock.start_sec(s)+p.interval_sec;
    era = 1;
    if isfield(clock,'restarts') && ~isempty(clock.restarts)
        r = clock.restarts;
        if any(interval(1)<r.gap_end_sec & interval(2)>r.gap_start_sec), continue, end
        era = era+sum(interval(1)>=r.gap_end_sec);
    end
    labels(end+1) = struct('probe',k,'segment',s,'era',era,'code',code, ...
        'interval_sec',interval,'bias_sec',0); %#ok<AGROW>
end
end
