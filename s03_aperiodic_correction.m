%% s03_aperiodic_correction.m
% Step 3. Remove the aperiodic (1/f) component from every trial's spectrum,
% in each analysis window.
%
% specparam (fooof 1.1), fixed mode, fitted to each trial separately with
% van Engen et al.'s settings (config.m). The fitted aperiodic line is
% evaluated at the 30 Morlet frequencies and subtracted from log power.
% Ed Vogel's lower-envelope fit is computed alongside, as a comparison.
%
% Output, per experiment and window: output/measures_e<N>_<window>.mat
%   trial_measures : table, one row per EEG trial (keys as in s02)
%     theta_uncorrected    mean log10 power, 4-7 Hz
%     theta_specparam      mean of (log power - aperiodic line), 4-7 Hz   <- primary predictor
%     theta_specparam_auc  trapezoid area of the same residual, 4-7 Hz (van Engen's measure)
%     theta_envelope       mean of Ed's lower-envelope residual, 4-7 Hz
%     envelope_exponent
%     aperiodic_offset, aperiodic_exponent, r_squared, n_peaks, has_theta_peak
%   residual_spectra : trials x 30, the specparam residual at every frequency (used in s06)
%   freqs, window_ms
% Fits are cached per participant in output/fooof_cache, so an interrupted
% run resumes where it stopped. Delete that folder after changing a setting.

cfg = config();
setup_fooof(cfg);
cache_dir = fullfile(cfg.output_dir, 'fooof_cache');
if ~isfolder(cache_dir)
    mkdir(cache_dir);
end

for exp_num = 1:numel(cfg.exp)
    for window = string(fieldnames(cfg.windows))'
        spectra = load(output_file(cfg, 'spectra', exp_num, window));
        fits = fit_all_participants(spectra, cfg, cache_dir, exp_num, window);

        residual_spectra = spectra.log_power - aperiodic_line(fits, cfg.freqs);   % trials x freqs
        [envelope_residual, envelope_exponent] = envelope_aperiodic(spectra.log_power', cfg.freqs);
        in_theta = cfg.freqs >= cfg.theta_band(1) & cfg.freqs <= cfg.theta_band(2);

        trial_measures = spectra.trial_keys;
        trial_measures.theta_uncorrected   = band_mean(spectra.log_power, cfg.freqs, cfg.theta_band);
        trial_measures.theta_specparam     = band_mean(residual_spectra, cfg.freqs, cfg.theta_band);
        trial_measures.theta_specparam_auc = trapz(cfg.freqs(in_theta), residual_spectra(:, in_theta), 2);
        trial_measures.theta_envelope      = band_mean(envelope_residual', cfg.freqs, cfg.theta_band);
        trial_measures.envelope_exponent   = envelope_exponent;
        trial_measures = [trial_measures, removevars(fits, 'peak_freq')]; %#ok<AGROW>

        freqs = cfg.freqs;
        window_ms = spectra.window_ms;
        save(output_file(cfg, 'measures', exp_num, window), ...
             'trial_measures', 'residual_spectra', 'freqs', 'window_ms');
    end
end


function fits = fit_all_participants(spectra, cfg, cache_dir, exp_num, window)
% specparam fits for every trial, one participant at a time, using the cache.
participants = unique(spectra.trial_keys.participant);
fits_per_participant = cell(numel(participants), 1);
for i = 1:numel(participants)
    participant = participants(i);
    cache_file = fullfile(cache_dir, sprintf('e%d_%s_participant%02d.mat', exp_num, window, participant));
    if isfile(cache_file)
        cached = load(cache_file, 'fits');
        fits_per_participant{i} = cached.fits;
        continue
    end
    is_own = spectra.trial_keys.participant == participant;
    fits = fit_specparam(spectra.log_power(is_own, :), cfg);
    save(cache_file, 'fits');
    fits_per_participant{i} = fits;
    fprintf('Exp %d %s participant %2d: %d trials fitted, %d failed\n', ...
        exp_num, window, participant, height(fits), nnz(isnan(fits.aperiodic_offset)));
end
% trial_keys are grouped by participant in ascending order, matching this concatenation.
fits = vertcat(fits_per_participant{:});
end
