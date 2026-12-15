%% s06_is_it_theta.m
% Step 6. Is the effect theta, rather than broadband power or the aperiodic fit?
% Primary specification throughout: published participants; Exp 1 set sizes
% 3 and 6 with a set-size factor.
%
%   A  Frequency profile. The two-stage t at each of the 30 frequencies, for
%      corrected power, uncorrected power, and uncorrected power with the
%      trial's aperiodic exponent and offset partialled out. Cluster-based
%      permutation test of the corrected and uncorrected profiles: each
%      permutation flips the sign of a participant's whole slope profile.
%   B  Band specificity. Corrected theta (4-7 Hz), alpha (8-12), beta (13-30);
%      theta with alpha partialled out; alpha and beta with the other bands
%      and with the aperiodic exponent and offset partialled out. Theta is the
%      hypothesized band; alpha and beta (2 bands x 2 windows x 2 experiments)
%      are exploratory and get Holm-adjusted p values (exploratory_bands).
%   C  Aperiodic parameters. Do the exponent and offset themselves predict
%      accuracy? Does theta survive partialling them out?
%   D  Peak vs no peak. Fit specparam to each participant's mean spectrum.
%      Does the effect hold in participants with no theta peak?
%
% A-D run for the delay and the pre-array window (Exp 1's pre-array effect
% needs the same specificity checks). participant_peaks.csv is delay only.
%
% Output: output/results/is_it_theta (.csv, .txt), exploratory_bands (.csv, .txt),
%         frequency_profile.csv, frequency_clusters (.csv, .txt), participant_peaks.csv

cfg = config();
setup_fooof(cfg);
APERIODIC = {'aperiodic_exponent', 'aperiodic_offset'};
WINDOWS = ["delay", "prearray"];
N_PERMUTATIONS = 5000;
rng(cfg.random_seed);
profiles = {};
clusters = {};
tests = {};
peaks = {};

for exp_num = 1:numel(cfg.exp)
    for window = WINDOWS
        [trials, set_size_term] = primary_trials( ...
            load_trials(cfg, exp_num, 'published', char(window)), exp_num);
        [uncorrected_spectra, residual_spectra] = spectra_for(cfg, exp_num, trials, window);
        spec = struct('exp_num', exp_num, 'window', window, 'set_size_term', set_size_term, ...
                      'min_trials', cfg.min_trials_per_participant);
        is_delay = window == "delay";

        % A: frequency profile
        [profiles{end+1}, clusters{end+1}] = frequency_profile(trials, spec, cfg, ...
            uncorrected_spectra, residual_spectra, APERIODIC, N_PERMUTATIONS); %#ok<SAGROW>

        % B: band specificity
        trials.theta_corrected = band_mean(residual_spectra, cfg.freqs, cfg.theta_band);
        trials.alpha_corrected = band_mean(residual_spectra, cfg.freqs, cfg.alpha_band);
        trials.beta_corrected  = band_mean(residual_spectra, cfg.freqs, cfg.beta_band);
        tests{end+1} = run_test(trials, spec, 'theta_corrected', {}, "theta (corrected)");              %#ok<SAGROW>
        tests{end+1} = run_test(trials, spec, 'alpha_corrected', {}, "alpha (corrected)");              %#ok<SAGROW>
        tests{end+1} = run_test(trials, spec, 'beta_corrected', {}, "beta (corrected)");                %#ok<SAGROW>
        tests{end+1} = run_test(trials, spec, 'theta_corrected', {'alpha_corrected'}, "theta | alpha"); %#ok<SAGROW>
        tests{end+1} = run_test(trials, spec, 'alpha_corrected', {'theta_corrected'}, "alpha | theta"); %#ok<SAGROW>
        tests{end+1} = run_test(trials, spec, 'beta_corrected', {'theta_corrected', 'alpha_corrected'}, ...
                                "beta | theta + alpha");                                        %#ok<SAGROW>
        tests{end+1} = run_test(trials, spec, 'alpha_corrected', APERIODIC, "alpha | exponent + offset"); %#ok<SAGROW>
        tests{end+1} = run_test(trials, spec, 'beta_corrected', APERIODIC, "beta | exponent + offset");   %#ok<SAGROW>

        % C: aperiodic parameters
        tests{end+1} = run_test(trials, spec, 'aperiodic_exponent', {}, "aperiodic exponent");          %#ok<SAGROW>
        tests{end+1} = run_test(trials, spec, 'aperiodic_offset', {}, "aperiodic offset");              %#ok<SAGROW>
        tests{end+1} = run_test(trials, spec, 'theta_uncorrected', APERIODIC, ...
                                "uncorrected theta | exponent + offset");                               %#ok<SAGROW>
        tests{end+1} = run_test(trials, spec, 'theta_specparam', APERIODIC, ...
                                "corrected theta | exponent + offset");                                 %#ok<SAGROW>

        % D: participants with and without a theta peak in this window's mean spectrum
        participant_peaks = theta_peaks(cfg, trials, uncorrected_spectra);
        if is_delay
            peaks{end+1} = add_labels(participant_peaks, 'experiment', exp_num); %#ok<SAGROW>
        end
        slopes = two_stage(trials, 'items_correct', 'theta_specparam', set_size_term, {}, ...
                           cfg.min_trials_per_participant);
        without_peak = ~ismember(slopes.participant, ...
                                 participant_peaks.participant(participant_peaks.has_theta_peak));
        label = sprintf("corrected theta, participants without a theta peak (%d of %d)", ...
                        nnz(without_peak), height(slopes));
        tests{end+1} = add_labels(summarize_effects(slopes.slope(without_peak)), ...
                                  'experiment', exp_num, 'window', window, 'test', label); %#ok<SAGROW>
    end
end
tests = vertcat(tests{:});
write_results(tests, cfg, 'is_it_theta');
write_results(holm_exploratory(tests), cfg, 'exploratory_bands');
writetable(vertcat(profiles{:}), fullfile(cfg.results_dir, 'frequency_profile.csv'));
write_results(vertcat(clusters{:}), cfg, 'frequency_clusters');
writetable(vertcat(peaks{:}), fullfile(cfg.results_dir, 'participant_peaks.csv'));


function [profile, clusters] = frequency_profile(trials, spec, cfg, uncorrected_spectra, ...
                                                residual_spectra, aperiodic, n_permutations)
% Two-stage t at each frequency (corrected, uncorrected, uncorrected | aperiodic),
% and cluster tests of the corrected and uncorrected profiles.
n_freqs = numel(cfg.freqs);
t_corrected = nan(n_freqs, 1);
t_uncorrected = nan(n_freqs, 1);
t_uncorrected_given_aperiodic = nan(n_freqs, 1);
slopes_corrected = [];      % participants x freqs
slopes_uncorrected = [];
for k = 1:n_freqs
    trials.corrected_at_freq = residual_spectra(:, k);
    trials.uncorrected_at_freq = uncorrected_spectra(:, k);
    corrected = two_stage(trials, 'items_correct', 'corrected_at_freq', spec.set_size_term, {}, spec.min_trials);
    uncorrected = two_stage(trials, 'items_correct', 'uncorrected_at_freq', spec.set_size_term, {}, spec.min_trials);
    assert(isequal(corrected.participant, uncorrected.participant));
    slopes_corrected(:, k) = corrected.slope; %#ok<AGROW>
    slopes_uncorrected(:, k) = uncorrected.slope; %#ok<AGROW>
    t_corrected(k) = summarize_effects(corrected.slope).t;
    t_uncorrected(k) = summarize_effects(uncorrected.slope).t;
    t_uncorrected_given_aperiodic(k) = run_test(trials, spec, 'uncorrected_at_freq', aperiodic, "").t;
end
profile = table(repmat(spec.exp_num, n_freqs, 1), repmat(spec.window, n_freqs, 1), cfg.freqs(:), ...
    t_corrected, t_uncorrected, t_uncorrected_given_aperiodic, 'VariableNames', {'experiment', ...
    'window', 'freq', 't_corrected', 't_uncorrected', 't_uncorrected_given_aperiodic'});
[peak_t, peak_index] = max(t_corrected);
fprintf('Exp %d %s: corrected profile peaks at %.1f Hz (t = %.2f)\n', spec.exp_num, spec.window, ...
        cfg.freqs(peak_index), peak_t);
clusters = [add_labels(cluster_test(slopes_corrected, cfg.freqs, n_permutations), 'measure', "corrected")
            add_labels(cluster_test(slopes_uncorrected, cfg.freqs, n_permutations), 'measure', "uncorrected")];
clusters = add_labels(clusters, 'experiment', spec.exp_num, 'window', spec.window);
end


function result = cluster_test(slopes, freqs, n_permutations)
% Cluster-based permutation test of a slope profile (participants x freqs).
% Clusters: adjacent frequencies with |t| above the two-tailed .05 threshold,
% same sign; cluster mass = sum of t. Null: on each permutation, every
% participant's whole profile is multiplied by one random sign, and the largest
% |mass| of any cluster is kept. p = share of permutations at least as large.
n_participants = size(slopes, 1);
threshold = tinv(0.975, n_participants - 1);
observed = find_clusters(profile_t(slopes), threshold);
null_max_mass = zeros(n_permutations, 1);
for i = 1:n_permutations
    signs = 2 * (rand(n_participants, 1) > 0.5) - 1;
    permuted = find_clusters(profile_t(slopes .* signs), threshold);
    null_max_mass(i) = max([0; abs(permuted.mass)]);
end
p = (1 + sum(null_max_mass >= abs(observed.mass)', 1)') / (n_permutations + 1);
freqs = freqs(:);
result = table(observed.direction, freqs(observed.first), freqs(observed.last), observed.mass, p, ...
    repmat(n_permutations, numel(p), 1), 'VariableNames', ...
    {'direction', 'freq_low', 'freq_high', 'mass', 'p', 'n_permutations'});
if isempty(p)
    result = table("none", NaN, NaN, NaN, NaN, n_permutations, 'VariableNames', result.Properties.VariableNames);
end
end


function t = profile_t(slopes)
% One-sample t against zero at each frequency (column).
t = mean(slopes, 1) ./ (std(slopes, 0, 1) / sqrt(size(slopes, 1)));
end


function clusters = find_clusters(t, threshold)
% Runs of adjacent frequencies with t > threshold (positive) or t < -threshold (negative).
direction = strings(0, 1);
first = zeros(0, 1);
last = zeros(0, 1);
mass = zeros(0, 1);
for sign_value = [1 -1]
    label = "positive";
    if sign_value < 0
        label = "negative";
    end
    above = [false, sign_value * t > threshold, false];
    starts = find(diff(above) == 1);
    stops = find(diff(above) == -1) - 1;
    for c = 1:numel(starts)
        direction(end+1, 1) = label; %#ok<AGROW>
        first(end+1, 1) = starts(c); %#ok<AGROW>
        last(end+1, 1) = stops(c); %#ok<AGROW>
        mass(end+1, 1) = sum(t(starts(c):stops(c))); %#ok<AGROW>
    end
end
clusters = struct('direction', direction, 'first', first, 'last', last, 'mass', mass);
end


function result = holm_exploratory(tests)
% Holm adjustment across the exploratory band tests: alpha and beta (corrected),
% every window and experiment. Theta is the hypothesized test and is not included.
result = tests(ismember(tests.test, ["alpha (corrected)", "beta (corrected)"]), :);
[sorted_p, order] = sort(result.p);
m = numel(sorted_p);
adjusted = min(1, cummax((m - (1:m)' + 1) .* sorted_p));
result.p_holm(order) = adjusted;
end


function [uncorrected_spectra, residual_spectra] = spectra_for(cfg, exp_num, trials, window)
% Full spectra (log power and specparam residual) for the rows of trials, in one window.
spectra = load(output_file(cfg, 'spectra', exp_num, char(window)), 'trial_keys', 'log_power');
measures = load(output_file(cfg, 'measures', exp_num, char(window)), 'residual_spectra');
keys = {'participant', 'condition', 'trial_slot'};
[~, row] = ismember(trials(:, keys), spectra.trial_keys(:, keys));
uncorrected_spectra = spectra.log_power(row, :);
residual_spectra = measures.residual_spectra(row, :);
end


function peaks = theta_peaks(cfg, trials, uncorrected_spectra)
% specparam on each participant's mean spectrum (mean power, then log10).
participants = unique(trials.participant);
mean_spectra = zeros(numel(participants), numel(cfg.freqs));
for i = 1:numel(participants)
    own = trials.participant == participants(i);
    mean_spectra(i, :) = log10(mean(10 .^ uncorrected_spectra(own, :), 1));
end
fits = fit_specparam(mean_spectra, cfg);
peaks = table(participants, fits.has_theta_peak, fits.peak_freq, ...
              'VariableNames', {'participant', 'has_theta_peak', 'theta_peak_freq'});
end


function result = run_test(trials, spec, predictor, covariates, label)
% Two-stage test of items correct on one predictor, covariates partialled out.
slopes = two_stage(trials, 'items_correct', predictor, spec.set_size_term, covariates, spec.min_trials);
result = add_labels(summarize_effects(slopes.slope), 'experiment', spec.exp_num, ...
                    'window', spec.window, 'test', label);
end
