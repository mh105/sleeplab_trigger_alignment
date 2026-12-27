function [windows, polarity] = filter_peak_polarity(windows, pairs, polarity)
%FILTER_PEAK_POLARITY Vote independently on accepted peaks in one segment.
% Supply the original votes on every finer grid and after resampling.
% Zero keeps the existing consistency and coverage checks in force.
vote = nargin < 3;
if vote
    polarity = zeros(size(pairs));
else
    assert(isequal(size(polarity),size(pairs)) && all(ismember(polarity,[-1 0 1])), ...
        'filter_peak_polarity:InvalidPolarity','Expected one signed vote per comparison.')
end
for j = 1:numel(pairs)
    accepted = windows.pair==pairs(j) & windows.status=="accepted";
    n = nnz(accepted);
    if vote && n>=20
        positive = nnz(windows.peak_r(accepted)>0);
        negative = nnz(windows.peak_r(accepted)<0);
        if max(positive,negative)>=0.80*n
            polarity(j) = sign(positive-negative);
        end
    end
    if polarity(j)~=0
        mismatch = accepted & sign(windows.peak_r)~=polarity(j);
        windows.status(mismatch) = "polarity mismatch";
    end
end
end
