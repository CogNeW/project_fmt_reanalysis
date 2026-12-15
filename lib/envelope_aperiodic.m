function [residual, exponent] = envelope_aperiodic(log_power, freqs)
%ENVELOPE_APERIODIC  Ed Vogel's lower-envelope 1/f fit (verify.py). Comparison method only.
%   [residual, exponent] = envelope_aperiodic(log_power, freqs)
%   log_power : freqs x spectra, log10 power
%   Fits a straight line in log-log space three times. After each fit, the
%   next fit uses only the points at or below the line (keeping the previous
%   points if fewer than 8 would remain). Returns log_power minus the third
%   line, exactly as in Ed's code.

N_ITERATIONS = 3;
MIN_POINTS = 8;

log_freq = log10(freqs(:));
use_point = true(size(log_power));
for iteration = 1:N_ITERATIONS
    [slope, intercept] = masked_line_fit(log_freq, log_power, use_point);
    below_line = log_power - (log_freq * slope + intercept) <= 0;
    enough_points = sum(below_line, 1) >= MIN_POINTS;
    use_point(:, enough_points) = below_line(:, enough_points);
end
residual = log_power - (log_freq * slope + intercept);
exponent = -slope(:);
end


function [slope, intercept] = masked_line_fit(x, Y, use_point)
% Least-squares line through the selected points of each column of Y.
n = sum(use_point, 1);
sum_x  = sum(x .* use_point, 1);
sum_y  = sum(Y .* use_point, 1);
sum_xx = sum(x.^2 .* use_point, 1);
sum_xy = sum(x .* Y .* use_point, 1);
denominator = n .* sum_xx - sum_x.^2;
denominator(denominator == 0) = 1;
slope = (n .* sum_xy - sum_x .* sum_y) ./ denominator;
intercept = (sum_y - slope .* sum_x) ./ n;
end
