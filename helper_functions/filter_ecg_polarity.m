function [windows, polarity] = filter_ecg_polarity(windows, polarity)
%FILTER_ECG_POLARITY Keep accepted ECG peaks of one sign per segment.
% Omit POLARITY on the original measurements. Pass that decision through
% unchanged after resampling, including zero for an inconclusive vote.
% Never replace the peak, reclassify ambiguous windows, or change EOG.
if nargin < 2
    [windows,polarity] = filter_peak_polarity(windows,"ECG");
else
    windows = filter_peak_polarity(windows,"ECG",polarity);
end
end
