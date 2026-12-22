function [windows, polarity] = filter_ecg_polarity(windows, polarity)
%FILTER_ECG_POLARITY Keep accepted ECG peaks of one sign per segment.
% Omit POLARITY on the original measurements. Pass that decision through
% unchanged after resampling, including zero for an inconclusive vote.
% Never replace the peak, reclassify ambiguous windows, or change EOG.
accepted = windows.pair == "ECG" & windows.status == "accepted";
if nargin < 2
    % Vote only after the signal, peak strength and ambiguity checks.
    % Without clear support leave all evidence for the usual timing and
    % polarity checks, including contradictions from sparse ECG data.
    polarity = 0;
    n = nnz(accepted);
    if n >= 20
        positive = nnz(windows.peak_r(accepted) > 0);
        negative = nnz(windows.peak_r(accepted) < 0);
        if max(positive,negative) >= 0.80*n
            polarity = sign(positive-negative);
        end
    end
end
if polarity ~= 0
    mismatch = accepted & sign(windows.peak_r) ~= polarity;
    windows.status(mismatch) = "polarity mismatch";
end
end
