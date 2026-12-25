function plan = plan_wide_search(flatlines,windows,clock,segments,usable)
%PLAN_WIDE_SEARCH Permit one retry after a shared clinical interruption.
% Only detect_edf_restarts supplies flatlines, on the continuous trigger
% clock. Decide eligibility and freeze the time grid before looking for
% peaks. Never use a wider search to resolve conflicting ordinary shifts.
plan = [];
if isempty(flatlines), return, end
% A terminal HD cutoff was placed on the unshifted trigger clock. A
% large advance could consume its entire filter guard and reach bad HD.
if ismember('auto_shortened',segments.Properties.VariableNames) && any(segments.auto_shortened)
    return
end
% A brief return between synchronous losses cannot supply five regular
% windows for a separate restart check. Exclude the entire cluster. Leave
% multiple distinct outages and long or weakly supported bridges for review.
flat = [flatlines(1,1) flatlines(end,2)];
if any(flatlines(2:end,1)-flatlines(1:end-1,2)>180) || ...
        sum(diff(flatlines,1,2))<0.5*diff(flat) || ...
        flat(1)<=clock.usable_sec(1) || flat(2)>=clock.usable_sec(2)
    return
end
starts = clock.start_sec;
stops = starts+segments.edf_duration_sec;
i = find(starts<flat(1),1,'last');
j = find(stops>flat(2),1);
if isempty(i) || isempty(j) || j>i+1, return, end
gap = flat;
if i~=j
    gap = [stops(i) starts(j)];
    overlap = min(flat(2),gap(2))-max(flat(1),gap(1));
    if overlap<0.8*diff(gap), return, end
end
left = min(gap(1),flat(1));
right = max(gap(2),flat(2));
% An empty final tenth guarantees ordinary coverage has failed, regardless
% of any proposed rate changes. Count polarity exclusions as evidence too.
valid = ismember(windows.status,["accepted","polarity mismatch"]);
if right>clock.usable_sec(2)-0.1*diff(clock.usable_sec) || ...
        any(valid & windows.time_sec>=left)
    return
end
before = windows.pair(windows.status=="accepted" & windows.time_sec<left & windows.segment==i);
if ~any(arrayfun(@(p) nnz(before==p)>=20,physiology_pairs())), return, end

% Use disjoint HD search spans as well as disjoint EDF observations.
margin = wide_search_seconds()+35;
t = unique(windows.local_sec(windows.segment==j));
t = t(t>=max(right-starts(j),usable(j,1))+margin & t<=usable(j,2)-margin);
if numel(t)<20, return, end
centers = t(round(linspace(1,numel(t),20)));
if any(diff(centers)<2*(wide_search_seconds()+33)), return, end
plan = struct('centers',centers,'restart',table(i,j,flat(1),flat(2),gap(1),gap(2), ...
    'VariableNames',{'before_segment','after_segment','flat_start_sec', ...
    'flat_end_sec','gap_start_sec','gap_end_sec'}));
end
