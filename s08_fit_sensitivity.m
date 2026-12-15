%% s08_fit_sensitivity.m
% Step 8. Do the band effects depend on how the aperiodic component is fitted?
%
% A change in spectral tilt that the fit misses would show up as a residual
% that is negative at low frequencies and positive at high ones: the shape of
% the Exp 2 pre-array profile. If an effect is such an artifact, it should
% change under a different fit. Each analysed trial is refitted, and the
% two-stage test is repeated for theta, alpha and beta, under:
%   none        uncorrected log power (no fit at all)
%   fixed 2-40  the primary fit (from s03)
%   fixed 2-30  the same, without 30-40 Hz, which has the most leverage on the slope
%   knee 2-40   a knee in the aperiodic component, so it can bend
% Primary specification (published participants; Exp 1 set sizes 3 and 6
% with a set-size factor), delay and pre-array windows.
%
% Output: output/results/fit_sensitivity (.csv, .txt), with the median R^2 of
%         each fit. Fits are cached per participant in output/fooof_cache_sensitivity.

cfg = config();
setup_fooof(cfg);
WINDOWS = ["delay", "prearray"];
BANDS = struct('theta', cfg.theta_band, 'alpha', cfg.alpha_band, 'beta', cfg.beta_band);
ALTERNATIVE_FITS = struct('label', {"fixed 2-30", "knee 2-40"}, ...
                          'mode',  {'fixed', 'knee'}, ...
                          'range', {[2 30], [2 40]});
cache_dir = fullfile(cfg.output_dir, 'fooof_cache_sensitivity');
if ~isfolder(cache_dir)
    mkdir(cache_dir);
end

results = {};
for exp_num = 1:numel(cfg.exp)
    for window = WINDOWS
        [trials, set_size_term] = primary_trials(load_trials(cfg, exp_num, 'published', char(window)), exp_num);
        [log_power, primary_residual] = spectra_for(cfg, exp_num, trials, window);

        corrections = {"none", log_power, NaN
                       "fixed 2-40", primary_residual, median(trials.r_squared, 'omitnan')};
        for fit = ALTERNATIVE_FITS
            fit_cfg = cfg;
            fit_cfg.specparam.aperiodic_mode = fit.mode;
            fit_cfg.specparam.fit_range = fit.range;
            cache_name = sprintf('e%d_%s_%s', exp_num, window, strrep(fit.label, ' ', '_'));
            fits = fit_by_participant(log_power, trials.participant, fit_cfg, cache_dir, cache_name);
            corrections(end+1, :) = {fit.label, log_power - aperiodic_line(fits, cfg.freqs), ...
                                     median(fits.r_squared, 'omitnan')}; %#ok<SAGROW>
        end

        for c = 1:size(corrections, 1)
            for band = string(fieldnames(BANDS))'
                trials.band_power = band_mean(corrections{c, 2}, cfg.freqs, BANDS.(band));
                slopes = two_stage(trials, 'items_correct', 'band_power', set_size_term, {}, ...
                                   cfg.min_trials_per_participant);
                result = add_labels(summarize_effects(slopes.slope), 'experiment', exp_num, ...
                    'window', window, 'fit', corrections{c, 1}, 'band', band);
                result.median_r_squared = corrections{c, 3};
                results{end+1} = result; %#ok<SAGROW>
            end
        end
    end
end
write_results(vertcat(results{:}), cfg, 'fit_sensitivity');


function [log_power, residual] = spectra_for(cfg, exp_num, trials, window)
% Log power and the primary specparam residual for the rows of trials.
spectra = load(output_file(cfg, 'spectra', exp_num, char(window)), 'trial_keys', 'log_power');
measures = load(output_file(cfg, 'measures', exp_num, char(window)), 'residual_spectra');
keys = {'participant', 'condition', 'trial_slot'};
[~, row] = ismember(trials(:, keys), spectra.trial_keys(:, keys));
log_power = spectra.log_power(row, :);
residual = measures.residual_spectra(row, :);
end


function fits = fit_by_participant(log_power, participant, fit_cfg, cache_dir, cache_name)
% fit_specparam on every row, one participant at a time, cached; rows stay in input order.
people = unique(participant);
fits_per_person = cell(numel(people), 1);
for i = 1:numel(people)
    cache_file = fullfile(cache_dir, sprintf('%s_participant%02d.mat', cache_name, people(i)));
    if isfile(cache_file)
        cached = load(cache_file, 'person_fits');
        fits_per_person{i} = cached.person_fits;
        continue
    end
    person_fits = fit_specparam(log_power(participant == people(i), :), fit_cfg);
    save(cache_file, 'person_fits');
    fits_per_person{i} = person_fits;
end
fits = fits_per_person{1}([], :);
fits(numel(participant), :) = fits_per_person{1}(1, :);    % preallocate
for i = 1:numel(people)
    fits(participant == people(i), :) = fits_per_person{i};
end
end
