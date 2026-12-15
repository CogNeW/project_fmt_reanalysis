%% s12_time_weighting.m
% Step 12. Did the Hann periodogram (s11) lose the Experiment 2 delay effect
% because it is noisy, or because it weights the middle of the window?
%
% A Hann taper weights power in time by roughly Hann^2, so a periodogram
% measures mostly the middle of 400-1500 ms. Averaging three Slepian tapers
% (s11) both lowers variance and spreads weight toward the edges, so s11
% cannot separate the two. Here the Morlet power time course (low variance,
% as in s02) is averaged over the delay window with Hann^2 weights instead
% of a flat average: Hann's time profile without its variance. The wavelet
% itself smooths in time (about +/-130 ms at 4 Hz), so the effective
% weighting is slightly broader than Hann^2.
%   A  Hann^2-weighted Morlet spectra, fitted with specparam as in s03:
%      corrected theta (band mean, AUC), uncorrected theta, corrected alpha,
%      and theta controlling for alpha -> accuracy; good - poor; median R^2.
%      The flat-average spectra are recomputed alongside as a check: they
%      must equal s02's delay spectra.
%      Also, to fill Table S1 alongside s11: theta restricted to 4-6 Hz
%      (flat and Hann^2); participants without a Welch theta peak (list from
%      s11) and van Engen et al.'s theta groups; within-person r of Hann^2
%      with flat adjusted theta. Run s11 first.
%   B  Time-resolved slope (descriptive): uncorrected theta (4-7 Hz, log10)
%      in TIME_BIN_MS bins across the delay window, two-stage slope per bin.
%
% Output: output/time_weighting/ (spectra, fooof cache),
%         output/results/time_weighting (.csv, .txt), time_weighting_fit_quality,
%         output/results/time_resolved_slope.csv

cfg = config();
setup_fooof(cfg);
EXP_NUM = 2;
DELAY_MS = cfg.windows.delay;
TIME_BIN_MS = 50;
LOW_THETA_BAND = [4 6];          % Hz; as in s11
out_dir = fullfile(cfg.output_dir, 'time_weighting');
cache_dir = fullfile(out_dir, 'fooof_cache');
if ~isfolder(cache_dir)
    mkdir(cache_dir);
end

spectra_file = fullfile(out_dir, sprintf('spectra_e%d.mat', EXP_NUM));
if ~isfile(spectra_file)
    compute_spectra(cfg, EXP_NUM, DELAY_MS, TIME_BIN_MS, spectra_file);
end
spectra = load(spectra_file);

% check: the flat average reproduces s02's delay spectra
reference = load(output_file(cfg, 'spectra', EXP_NUM, 'delay'), 'trial_keys', 'log_power');
assert(isequal(reference.trial_keys, spectra.trial_keys), 'Trial keys differ from s02.');
fprintf('Flat-average spectra vs s02: max |difference| = %.3g (log10 power)\n', ...
        max(abs(reference.log_power - spectra.flat_log_power), [], 'all'));

trials = primary_trials(load_trials(cfg, EXP_NUM, 'published', 'delay'), EXP_NUM);
keys = {'participant', 'condition', 'trial_slot'};
[~, row] = ismember(trials(:, keys), spectra.trial_keys(:, keys));
spec = struct('exp_num', EXP_NUM, 'set_size_term', 'none', 'min_trials', cfg.min_trials_per_participant);
results = {};

% A: Hann^2-weighted spectra
fits = fit_by_participant(cfg, spectra.hann_log_power, spectra.trial_keys.participant, cache_dir);
residual = spectra.hann_log_power - aperiodic_line(fits, cfg.freqs);
in_theta = cfg.freqs >= cfg.theta_band(1) & cfg.freqs <= cfg.theta_band(2);
trials.hann_theta_specparam = band_mean(residual(row, :), cfg.freqs, cfg.theta_band);
trials.hann_theta_specparam_auc = trapz(cfg.freqs(in_theta), residual(row, in_theta), 2);
trials.hann_theta_uncorrected = band_mean(spectra.hann_log_power(row, :), cfg.freqs, cfg.theta_band);
trials.hann_alpha_specparam = band_mean(residual(row, :), cfg.freqs, cfg.alpha_band);
trials.hann_low_theta_specparam = band_mean(residual(row, :), cfg.freqs, LOW_THETA_BAND);
flat = load(output_file(cfg, 'measures', EXP_NUM, 'delay'), 'trial_measures', 'residual_spectra');
[~, flat_row] = ismember(trials(:, keys), flat.trial_measures(:, keys));
trials.low_theta_specparam = band_mean(flat.residual_spectra(flat_row, :), cfg.freqs, LOW_THETA_BAND);
for column = {'theta_specparam', 'hann_theta_specparam', 'hann_theta_specparam_auc', ...
              'theta_uncorrected', 'hann_theta_uncorrected', 'hann_alpha_specparam', ...
              'low_theta_specparam', 'hann_low_theta_specparam'}
    results{end+1} = run_test(trials, spec, column{1}, {}); %#ok<SAGROW>
end
results{end+1} = run_test(trials, spec, 'hann_theta_specparam', {'hann_alpha_specparam'});
for column = {'theta_specparam', 'hann_theta_specparam'}
    binned = good_minus_poor(trials, column{1}, EXP_NUM);
    results{end+1} = add_labels(summarize_effects(binned.difference), 'experiment', EXP_NUM, ...
        'predictor', string(column{1}), 'covariates', "", 'test', "good - poor"); %#ok<SAGROW>
end

% A (continued): participant subgroups, for flat and Hann^2-weighted theta
welch = readtable(fullfile(cfg.results_dir, 'welch_theta_peaks.csv'));
welch = welch(welch.experiment == EXP_NUM, :);
for column = {'theta_specparam', 'hann_theta_specparam'}
    slopes = two_stage(trials, 'items_correct', column{1}, spec.set_size_term, {}, spec.min_trials);
    without_peak = ~ismember(slopes.participant, welch.participant(welch.has_welch_theta_peak == 1));
    groups = {without_peak, "participants without a Welch theta peak"};
    [in_their_group, in_comparison] = vanengen_groups(cfg, EXP_NUM, slopes.participant);
    groups(end+1, :) = {in_their_group, "van Engen theta group: true"};
    groups(end+1, :) = {in_comparison, "van Engen theta group: false"};
    for g = 1:size(groups, 1)
        results{end+1} = add_labels(summarize_effects(slopes.slope(groups{g, 1})), 'experiment', EXP_NUM, ...
            'predictor', string(column{1}), 'covariates', "", 'test', groups{g, 2}); %#ok<SAGROW>
    end
end

% A (continued): agreement of Hann^2-weighted with flat adjusted theta
people = unique(trials.participant);
r = nan(numel(people), 1);
for i = 1:numel(people)
    own = trials.participant == people(i);
    r(i) = corr(trials.hann_theta_specparam(own), trials.theta_specparam(own), 'Rows', 'complete');
end
results{end+1} = add_labels(summarize_effects(atanh(r)), 'experiment', EXP_NUM, ...
    'predictor', "r(Hann^2, Morlet) theta specparam, Fisher z", 'covariates', "", 'test', "within-person correlation");

write_results(vertcat(results{:}), cfg, 'time_weighting');
fit_quality = table(repmat(EXP_NUM, 2, 1), ["flat"; "hann_squared"], ...
    [median(trials.r_squared, 'omitnan'); median(fits.r_squared(row), 'omitnan')], ...
    'VariableNames', {'experiment', 'weighting', 'median_r_squared'});
write_results(fit_quality, cfg, 'time_weighting_fit_quality');

% B: time-resolved slope of uncorrected theta
bin_centres = spectra.bin_centres_ms;
profile = cell(numel(bin_centres), 1);
for b = 1:numel(bin_centres)
    trials.bin_theta = spectra.binned_theta(row, b);
    slopes = two_stage(trials, 'items_correct', 'bin_theta', spec.set_size_term, {}, spec.min_trials);
    profile{b} = add_labels(summarize_effects(slopes.slope), 'experiment', EXP_NUM, ...
                            'bin_centre_ms', bin_centres(b));
end
writetable(vertcat(profile{:}), fullfile(cfg.results_dir, 'time_resolved_slope.csv'));


function compute_spectra(cfg, exp_num, delay_ms, bin_ms, spectra_file)
% Morlet power over the delay window as (1) a flat average, (2) a Hann^2-
% weighted average, and (3) uncorrected theta in consecutive time bins.
% F3/F4/Fz power averaged, then log10, as in s02.
exp_cfg = cfg.exp(exp_num);
participants = list_participants(exp_cfg);
in_theta = cfg.freqs >= cfg.theta_band(1) & cfg.freqs <= cfg.theta_band(2);
keys = cell(numel(participants), 1);
flat = cell(numel(participants), 1);
hann = cell(numel(participants), 1);
binned = cell(numel(participants), 1);
for i = 1:numel(participants)
    loaded = load(segmented_file(exp_cfg, participants(i)), 'eeg');
    eeg = loaded.eeg;
    [~, channel_index] = ismember(cfg.frontal_channels, eeg.chanLabels);
    in_delay = eeg.time_long >= delay_ms(1) & eeg.time_long <= delay_ms(2);
    delay_times = eeg.time_long(in_delay);
    n = nnz(in_delay);
    hann_weights = zeros(numel(eeg.time_long), 1);
    hann_weights(in_delay) = (0.5 - 0.5 * cos(2 * pi * (0:n - 1)' / (n - 1))) .^ 2;
    bin_edges = delay_ms(1):bin_ms:delay_ms(2);
    bin_weights = zeros(numel(eeg.time_long), numel(bin_edges) - 1);
    for b = 1:numel(bin_edges) - 1
        bin_weights(:, b) = eeg.time_long >= bin_edges(b) & eeg.time_long < bin_edges(b + 1);
    end

    has_eeg = ~isnan(eeg.data(:, :, 1, 1));
    [condition, trial_slot] = find(has_eeg);
    frontal = permute(eeg.data(:, :, channel_index, :), [4 1 2 3]);
    frontal = reshape(frontal, size(frontal, 1), [], numel(channel_index));
    frontal = frontal(:, has_eeg(:), :);

    flat_power = 0;
    weighted_power = 0;                                  % freqs x trials x (1 + bins)
    for ch = 1:numel(channel_index)
        flat_power = flat_power + morlet_power(frontal(:, :, ch), cfg.freqs, cfg.wavelet_cycles, ...
                                               cfg.sampling_rate, in_delay(:));
        weighted_power = weighted_power + morlet_power(frontal(:, :, ch), cfg.freqs, cfg.wavelet_cycles, ...
                                                       cfg.sampling_rate, [hann_weights, bin_weights]);
    end
    flat{i} = log10(flat_power / numel(channel_index))';
    hann{i} = log10(weighted_power(:, :, 1) / numel(channel_index))';
    binned_log = log10(weighted_power(in_theta, :, 2:end) / numel(channel_index));
    binned{i} = squeeze(mean(binned_log, 1));                                  % trials x bins
    keys{i} = table(repmat(participants(i), numel(condition), 1), condition, trial_slot, ...
                    'VariableNames', {'participant', 'condition', 'trial_slot'});
    fprintf('Exp %d participant %2d: %d trials (%d delay samples)\n', exp_num, participants(i), ...
            numel(condition), numel(delay_times));
end
trial_keys = vertcat(keys{:});
flat_log_power = vertcat(flat{:});
hann_log_power = vertcat(hann{:});
binned_theta = vertcat(binned{:});
bin_centres_ms = bin_edges(1:end - 1) + bin_ms / 2;
save(spectra_file, 'trial_keys', 'flat_log_power', 'hann_log_power', 'binned_theta', 'bin_centres_ms');
end


function fits = fit_by_participant(cfg, log_power, participant, cache_dir)
% specparam on every trial (cfg.specparam settings), cached per participant.
people = unique(participant);
fits = cell(numel(people), 1);
for i = 1:numel(people)
    cache_file = fullfile(cache_dir, sprintf('participant%02d.mat', people(i)));
    if isfile(cache_file)
        cached = load(cache_file, 'person_fits');
        fits{i} = cached.person_fits;
        continue
    end
    person_fits = fit_specparam(log_power(participant == people(i), :), cfg);
    save(cache_file, 'person_fits');
    fits{i} = person_fits;
    fprintf('Participant %2d: %d trials fitted\n', people(i), height(person_fits));
end
fits = vertcat(fits{:});
end


function result = run_test(trials, spec, predictor, covariates)
% Two-stage test of items correct on one predictor, covariates partialled out.
slopes = two_stage(trials, 'items_correct', predictor, spec.set_size_term, covariates, spec.min_trials);
result = add_labels(summarize_effects(slopes.slope), 'experiment', spec.exp_num, 'predictor', string(predictor), ...
                    'covariates', string(strjoin(covariates, ' + ')), 'test', "two-stage");
end
