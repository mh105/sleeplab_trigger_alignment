function [usable_mask, sample_bounds] = usable_edf_mask( ...
    matched_mask, segments, edf_input, usable_sec)
%USABLE_EDF_MASK Intersect segment-local ranges with delivered EDF support.
% Manual times are [start,end) in seconds. A full endpoint includes the
% last trigger sample, as in concatenate_eeg_segments. Returned EDF sample
% bounds are one-based and inclusive, including any resampling edge loss.

fs = edf_input.Fs;
start = 1 + (segments.edf_start_sample-1) * (fs/edf_input.trigger_Fs);
usable_mask = false(size(matched_mask));
sample_bounds = zeros(height(segments),2);
for s = 1:height(segments)
    first = start(s) + ceil(usable_sec(s,1)*fs);
    last = start(s) + ceil(usable_sec(s,2)*fs) - 1;
    if usable_sec(s,2) == segments.edf_duration_sec(s)
        last = last + 1;
    end
    supported = matched_mask(first:last);
    assert(any(supported),'usable_edf_mask:EmptyRange', ...
        'Segment %d has no supported samples in its usable range.',s)
    usable_mask(first:last) = supported;
    sample_bounds(s,:) = first-1 + [find(supported,1) find(supported,1,'last')];
end
end
