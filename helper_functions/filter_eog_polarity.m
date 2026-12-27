function [windows, polarity] = filter_eog_polarity(windows, polarity)
%FILTER_EOG_POLARITY Keep independent signs for [EOG_M2 EOG_bipolar].
% Clipping-mask recovery and ordinary windows share the same vote.
pairs = ["EOG_M2" "EOG_bipolar"];
if nargin < 2
    [windows,polarity] = filter_peak_polarity(windows,pairs);
else
    windows = filter_peak_polarity(windows,pairs,polarity);
end
end
