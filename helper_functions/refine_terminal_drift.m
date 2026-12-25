function [probe,issue] = refine_terminal_drift(candidate,short,long,polarity)
%REFINE_TERMINAL_DRIFT Validate a sustained change and, at most, one nested ramp.
% Both grids contain original measured lags on the same segment clock.
% Estimate the ordinary and first extra slope from the regular windows.
% Never add high-density measurements to the ten recording-wide bins.
issue = [];
pair = candidate.pair;
limits = candidate.interval_sec;
stop = limits(2);
probe = struct('pair',pair,'interval_sec',limits,'status',"review", ...
    'reason',"",'secondary',[],'witnesses',[],'zones',zeros(0,3));
% The short grid can localize a sharp onset. The longer grid provides the
% first choice for resolving small residual slopes in noisy observations.
short = filter_ecg_polarity(short,polarity);
long = filter_ecg_polarity(long,polarity);
onset = candidate.clock.zones(1);
for width = [20 10]
    if width==20, grid=long; else, grid=short; end
    w = evidence(grid,pair,polarity);
    first = fit_terminal_drift(w.time_sec,w.delay_sec,width,limits);
    if ismember(first.status,["accepted","retry"]), break, end
end
probe.initial = first;
probe.before = grid;
probe.width_sec = width;
if ~ismember(first.status,["accepted","retry"])
    % A coarse bend can also be an ordinary bounded ramp. Leave those
    % proposals to the existing jump / temporary drift checks.
    probe = [];
    return
end

local = evidence(short,pair,polarity);
center = round(onset/60)*60;
local = local(abs(local.time_sec-center)<=720,:);
onset = first.zone(1);
if nnz(local.time_sec<center)>=5 && nnz(local.time_sec>center)>=5
    refined = terminal_hinge(local.time_sec,local.delay_sec,stop);
    onset = refined.zones(1);
end
regular = candidate.coarse;
initial = terminal_hinge(regular.time_sec,regular.delay_sec,stop,onset);
probe.model = initial;
probe.initial_model = initial;
probe.first = first;
probe.edges = [onset stop];
probe.zones = initial.zones;
probe.reason = first.reason;
if sign(initial.zones(3))~=sign(first.zone(3)) || onset<=limits(1) || onset>=stop
    issue = reject("Coarse and fine terminal estimates disagree");
    return
end

% Retry only a supported first slope that fails timing validation. Never
% use the extra fit to bypass a gap, a jump or a polarity disagreement.
y = w.delay_sec-physiology_delay(initial,w.time_sec);
inside = w.time_sec>=onset+width/2 & w.time_sec<=stop-width/2;
errors = sort(abs(y(inside)));
if isempty(errors)
    issue = reject("No observations inside the terminal interval");
    return
end
probe.initial_p95_sec = errors(ceil(.95*numel(errors)));
if first.status=="retry" || probe.initial_p95_sec>.015 || abs(median(y(inside)))>.010
    extra = fit_residual_drift(w.time_sec,y,width,probe.edges,false);
    probe.secondary = extra;
    if extra.status~="accepted"
        issue = reject(extra.reason);
        return
    end
    % Validate the original change again, with all its original thresholds.
    adjusted = w.delay_sec-increment(extra.zone,w.time_sec);
    probe.first = fit_terminal_drift(w.time_sec,adjusted,width,limits);
    if probe.first.status~="accepted"
        issue = reject("After removing secondary drift: "+probe.first.reason);
        return
    end
    probe.edges = unique([onset extra.zone(1:2) stop]);
    knots = probe.edges(:);
    delay = increment(initial.zones,knots)+increment(extra.zone,knots);
    probe.zones = [knots(1:end-1) knots(2:end) diff(delay)];
end
% Confirm that the rate actually applied agrees with the independent
% fine-window fit at every change in slope, including the last sample.
f = probe.first;
times = unique([onset f.zone(1) stop]);
local_delay = f.baseline(1)+f.baseline(2)*times+increment(f.zone,times);
if max(abs(local_delay-physiology_delay(initial,times)))>.015
    issue = reject("Terminal correction disagrees with the validated local clock");
    return
end
probe.model.zones = probe.zones;
[probe.witnesses,issue] = witnesses(grid,probe,polarity);
if ~isempty(issue), return, end
probe.status = "accepted";
probe.reason = probe.first.reason;
end

function w = evidence(grid,pair,polarity)
w = grid(grid.pair==pair & grid.status=="accepted",:);
if (pair=="ECG" && polarity==0) || abs(mean(sign(w.peak_r)))<.8
    w = w([],:);
end
end

function [support,issue] = witnesses(grid,probe,polarity)
% Each comparison has to recover the incremental correction independently.
% Constant biases are learned here, never from the delivered observations.
issue = [];
support = struct('pair',{},'bias_sec',{},'fit',{});
initial = probe.initial_model;
extra = probe.secondary;
width = probe.width_sec;
[pairs,priority] = physiology_pairs();
for pair = pairs(priority)
    if pair==probe.pair, continue, end
    w = evidence(grid,pair,polarity);
    if isempty(w), continue, end
    % A reliable flat comparison can contradict the proposed rise even
    % when it has no independent change to fit. A constant bias cancels.
    observed = w.delay_sec-physiology_delay(probe.model,w.time_sec);
    if conflict(w.time_sec,observed,initial.zones,width) || ...
            (~isempty(extra) && conflict(w.time_sec,observed,extra.zone,width))
        issue = reject("Conflicting observed drift from "+pair);
        return
    end
    if isempty(extra), continue, end
    residual = w.delay_sec-physiology_delay(initial,w.time_sec);
    other = fit_residual_drift(w.time_sec,residual,width,initial.zones(1:2),true);
    if other.status~="accepted", continue, end
    knots = unique([extra.zone(1:2) other.zone(1:2)]);
    mismatch = increment(extra.zone,knots)-increment(other.zone,knots);
    if sign(other.zone(3))~=sign(extra.zone(3)) || max(abs(mismatch))>.005
        issue = reject("Conflicting secondary correction from "+pair);
        return
    end
    if abs(other.bias_sec)<=.015
        support(end+1) = struct('pair',pair,'bias_sec',other.bias_sec,'fit',other); %#ok<AGROW>
    end
end
end

function yes = conflict(t,r,zone,width)
% Compare residuals over the first and last fifths, including for a
% change that lasts to the final sample. Require stable observations.
span = zone(2)-zone(1);
a = r(t>=zone(1)+width/2 & t<=zone(1)+span/5);
b = r(t>=zone(2)-span/5 & t<=zone(2)-width/2);
yes = false;
if min(numel(a),numel(b))<4, return, end
noise = max(median(abs(a-median(a))),median(abs(b-median(b))));
yes = abs(median(b)-median(a))>max(.0075,3*noise);
end

function d = increment(z,t)
d = z(3)*max(0,min(1,(t-z(1))/(z(2)-z(1))));
end

function issue = reject(reason)
issue = MException('fit_physiology_alignment:UnresolvedTerminalDrift', ...
    'Terminal drift requires review. %s.',reason);
end
