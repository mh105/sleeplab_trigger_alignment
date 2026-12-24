function heading = edf_restart_heading(r)
%EDF_RESTART_HEADING Distinguish a clinical outage from a trigger gap.
changes = compose("Before segment %d   %+.2f ms",r.after_segment,1000*r.shift_sec);
within = r.before_segment==r.after_segment;
if any(within)
    duration_sec = r.flat_end_sec(within)-r.flat_start_sec(within);
    changes(within) = compose("Within segment %d   %.2f s   %+.2f ms", ...
        r.after_segment(within),duration_sec,1000*r.shift_sec(within));
end
if numel(changes)>3
    changes = [changes(1:3); compose("%d more",numel(changes)-3)];
end
heading = "Teal dashes bound EDF flatlines   |   Offset shifts   |   " + strjoin(changes,'   |   ');
end
