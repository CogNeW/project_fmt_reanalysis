function line = aperiodic_line(fits, freqs)
%APERIODIC_LINE  Fitted specparam aperiodic component, log10 power, at freqs.
%   line = aperiodic_line(fits, freqs)   fits from fit_specparam; line is spectra x freqs.
%   Fixed mode: offset - exponent * log10(f).
%   Knee mode (fits has aperiodic_knee): offset - log10(knee + f ^ exponent).
freqs = freqs(:)';
if ismember('aperiodic_knee', fits.Properties.VariableNames)
    line = fits.aperiodic_offset - log10(fits.aperiodic_knee + freqs .^ fits.aperiodic_exponent);
else
    line = fits.aperiodic_offset - fits.aperiodic_exponent * log10(freqs);
end
end
