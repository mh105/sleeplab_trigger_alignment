function [linear_fit, residual_sec, r_squared] = ...
    fit_trigger_clock(eeg_elapsed_sec, cumulative_difference_sec, tolerance_sec, segment_i)
%FIT_TRIGGER_CLOCK Regress only observed pulse times and enforce linearity.

linear_fit = polyfit(eeg_elapsed_sec, cumulative_difference_sec, 1);
fitted_difference_sec = polyval(linear_fit, eeg_elapsed_sec);
residual_sec = cumulative_difference_sec - fitted_difference_sec;

sum_squared_residual = sum(residual_sec .^ 2);
centered_difference_sec = ...
    cumulative_difference_sec - mean(cumulative_difference_sec);
total_sum_squares = sum(centered_difference_sec .^ 2);
comparison_scale = max([abs(cumulative_difference_sec); 1]);
roundoff_sum_squares = ...
    numel(cumulative_difference_sec) * (10 * eps(comparison_scale)) ^ 2;
if numel(cumulative_difference_sec) < 3
    r_squared = NaN;
elseif total_sum_squares <= roundoff_sum_squares
    r_squared = double(sum_squared_residual <= roundoff_sum_squares);
else
    r_squared = 1 - sum_squared_residual ./ total_sum_squares;
end

max_abs_residual_sec = max(abs(residual_sec));
if max_abs_residual_sec > tolerance_sec + 10 * eps(comparison_scale)
    error('extract_segments:NonlinearClockDrift', ...
        ['Segment %d is not consistent with linear clock drift. Maximum ' ...
         'detrended residual %.6f s exceeds the %.6f s tolerance.'], ...
        segment_i, max_abs_residual_sec, tolerance_sec)
end
end
