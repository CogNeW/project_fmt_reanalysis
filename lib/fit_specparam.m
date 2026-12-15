function fits = fit_specparam(log_power, cfg)
%FIT_SPECPARAM  specparam (fooof) fit of many spectra, with the cfg.specparam settings.
%   fits = fit_specparam(log_power, cfg)
%   log_power : spectra x numel(cfg.freqs), log10 power on the Morlet frequencies
%   fits      : table, one row per spectrum, with aperiodic_offset,
%               aperiodic_exponent, r_squared, n_peaks, has_theta_peak and
%               peak_freq (centre of the tallest theta-band peak, NaN if none).
%               With aperiodic_mode 'knee' it also has aperiodic_knee.
%               Rows where the fit failed are NaN. Evaluate the fitted line
%               with aperiodic_line(fits, freqs).
%
%   The Morlet frequencies are log-spaced but fooof needs evenly spaced
%   frequencies, so each spectrum is linearly interpolated (in log power) onto
%   cfg.specparam.fit_freqs. All spectra go to Python in one FOOOFGroup call,
%   which runs the same per-spectrum fit as FOOOF.fit.
%   Call setup_fooof(cfg) first.

sp = cfg.specparam;
n_spectra = size(log_power, 1);
power_on_grid = 10 .^ interp1(cfg.freqs, log_power', sp.fit_freqs)';     % spectra x grid

model = py.fooof.FOOOFGroup(pyargs( ...
    'peak_width_limits', py.list(num2cell(sp.peak_width_limits)), ...
    'max_n_peaks',       sp.max_n_peaks, ...
    'min_peak_height',   sp.min_peak_height, ...
    'peak_threshold',    sp.peak_threshold, ...
    'aperiodic_mode',    sp.aperiodic_mode, ...
    'verbose',           false));
model.fit(py.numpy.array(sp.fit_freqs), py.numpy.array(power_on_grid), py.list(num2cell(sp.fit_range)));

aperiodic = double(model.get_params('aperiodic_params'));    % spectra x [offset, (knee,) exponent]
is_knee = strcmp(sp.aperiodic_mode, 'knee');
r_squared = double(model.get_params('r_squared'));
peaks = double(model.get_params('peak_params'));             % peaks x [freq, power, width, spectrum (0-based)]

n_peaks = zeros(n_spectra, 1);
peak_freq = nan(n_spectra, 1);
tallest_theta_power = -inf(n_spectra, 1);
if ~isempty(peaks)
    peaks = peaks(~isnan(peaks(:, 1)), :);
    spectrum_of_peak = peaks(:, 4) + 1;
    n_peaks = accumarray(spectrum_of_peak, 1, [n_spectra 1]);
    is_theta = peaks(:, 1) >= cfg.theta_band(1) & peaks(:, 1) <= cfg.theta_band(2);
    for p = find(is_theta)'
        s = spectrum_of_peak(p);
        if peaks(p, 2) > tallest_theta_power(s)
            tallest_theta_power(s) = peaks(p, 2);
            peak_freq(s) = peaks(p, 1);
        end
    end
end
has_theta_peak = ~isnan(peak_freq);

fits = table(aperiodic(:, 1), aperiodic(:, end), r_squared(:), n_peaks, has_theta_peak, peak_freq, ...
    'VariableNames', {'aperiodic_offset', 'aperiodic_exponent', 'r_squared', ...
                      'n_peaks', 'has_theta_peak', 'peak_freq'});
if is_knee
    fits = addvars(fits, aperiodic(:, 2), 'After', 'aperiodic_exponent', 'NewVariableNames', 'aperiodic_knee');
end
failed = isnan(fits.aperiodic_offset);
fits.r_squared(failed) = NaN;
fits.n_peaks(failed) = NaN;
end
