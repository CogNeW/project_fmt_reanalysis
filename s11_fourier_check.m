%% s11_fourier_check.m
% Step 11. Do the key delay results (Experiments 1 and 2) hold with Fourier spectra instead
% of Morlet wavelets, and if not, is that because single-trial periodograms
% are noisy?
%
% The Morlet pipeline (s02-s03) averages power over every time point in a
% window and smooths across frequency. Here each 1,100 ms window (delay
% 400-1500 ms; cue baseline -1100-0 ms) gets one Fourier spectrum per trial,
% F3/F4/Fz power averaged, fitted with specparam (cfg.specparam settings) at
% the native FFT frequencies, 2-40 Hz, under two estimators:
%   hann        one Hann-tapered periodogram, as in van Engen et al. (2026).
%               High variance: each frequency bin rests on one taper.
%   multitaper  the mean over MULTITAPER_COUNT Slepian tapers with half-
%               bandwidth MULTITAPER_HALF_BANDWIDTH Hz. Same window, lower
%               variance, at the cost of frequency smoothing.
%   slepian1    the first Slepian taper alone. Its time weighting is close to
%               Hann's (centre-weighted), so hann vs multitaper differs in both
%               variance and time weighting, but slepian1 vs multitaper differs
%               mainly in variance (the number of tapers).
% Peak status follows van Engen et al.: Welch spectra (2 s Hann segments, no
% overlap) over the whole epoch, averaged over each participant's analysed
% trials, then one specparam fit per participant. The pre-array window
% (400 ms, 2.5 Hz resolution) is too short for an FFT estimate of 4-7 Hz.
%
% Per estimator:
%   A  Primary test: delay theta (band mean, AUC, uncorrected) -> items correct.
%   B  Baseline: delay - cue (AUC), cue as a covariate, cue alone, and the
%      paired slope difference (delay vs delay - cue).
%   C  Good - poor (Adam's bins): band mean and AUC, and AUC with the baseline.
%   D  Participants without a Welch theta peak; and within / outside van
%      Engen et al.'s own theta-peak group (lib/vanengen_groups).
%   F  Alpha leakage: both low-variance estimators smooth across frequency
%      (multitaper +/-2 Hz), so 8-9 Hz alpha could reach the top of the theta
%      band. Delay alpha (8-12 Hz) alone, theta controlling for alpha, and
%      theta restricted to LOW_THETA_BAND (4-6 Hz).
%   E  Agreement with Morlet: within-person r between this estimator's delay
%      theta and the Morlet delay theta (s03), uncorrected and corrected.
%   G  Estimator x correction: per participant, how much the slope falls from
%      Morlet to this estimator (Morlet - estimator), for raw and for adjusted
%      theta, and the difference between the two reductions.
%   Median single-trial R^2 is printed.
%
% Also writes output/results/welch_theta_peaks.csv (read by s12).
% Output: output/fourier/ (spectra, fooof caches),
%         output/results/fourier_check (.csv, .txt), fourier_fit_quality (median R^2)

cfg = config();
setup_fooof(cfg);
EXPERIMENTS = [1 2];             % Exp 1 added to test van Engen et al.'s Exp 1 theta group (Table S1 stays Exp 2)
ESTIMATORS = ["hann", "multitaper", "slepian1"];
MULTITAPER_HALF_BANDWIDTH = 2;    % Hz
MULTITAPER_COUNT = 3;             % 2 * time-bandwidth product - 1, rounded down
WINDOWS = struct('name', {'delay', 'cue_baseline'}, 'ms', {[400 1500], [-1100 0]});
WELCH_SEGMENT_MS = 2000;
LOW_THETA_BAND = [4 6];          % Hz; >= 2 Hz below alpha, beyond the multitaper smoothing
fourier_dir = fullfile(cfg.output_dir, 'fourier');
if ~isfolder(fourier_dir)
    mkdir(fourier_dir);
end
multitaper = struct('half_bandwidth', MULTITAPER_HALF_BANDWIDTH, 'count', MULTITAPER_COUNT);

results = {};
fit_quality = {};
welch_peaks = {};
for exp_num = EXPERIMENTS
    spectra_file = fullfile(fourier_dir, sprintf('spectra_e%d.mat', exp_num));
    if ~isfile(spectra_file)
        compute_spectra(cfg, exp_num, WINDOWS, ESTIMATORS, multitaper, WELCH_SEGMENT_MS, spectra_file);
    end
    spectra = load(spectra_file);
    morlet = load_trials(cfg, exp_num, 'published', 'delay');
    morlet = renamevars(morlet(:, {'participant', 'condition', 'trial_slot', 'theta_uncorrected', 'theta_specparam'}), ...
                        {'theta_uncorrected', 'theta_specparam'}, {'morlet_theta_uncorrected', 'morlet_theta_specparam'});

    for estimator = ESTIMATORS
        cache_dir = fullfile(fourier_dir, "fooof_cache_" + estimator);
        if ~isfolder(cache_dir)
            mkdir(cache_dir);
        end
        trials = usable_trials(cfg, exp_num);
        for w = 1:numel(WINDOWS)
            window = WINDOWS(w).name;
            measures = fit_window(cfg, spectra, estimator, window, cache_dir, exp_num, LOW_THETA_BAND);
            measured = measures.Properties.VariableNames(4:end);
            measures = renamevars(measures, measured, strcat(window, '_', measured));
            trials = innerjoin(trials, measures, 'Keys', {'participant', 'condition', 'trial_slot'});
        end
        trials = innerjoin(trials, morlet, 'Keys', {'participant', 'condition', 'trial_slot'});
        [trials, set_size_term] = primary_trials(trials, exp_num);
        spec = struct('exp_num', exp_num, 'estimator', estimator, 'set_size_term', set_size_term, ...
                      'min_trials', cfg.min_trials_per_participant);

        % A: primary test
        for column = {'delay_theta_specparam', 'delay_theta_specparam_auc', 'delay_theta_uncorrected'}
            results{end+1} = run_test(trials, spec, column{1}, {}, "two-stage"); %#ok<SAGROW>
        end

        % B: baseline
        trials.baseline_subtracted = trials.delay_theta_specparam_auc - trials.cue_baseline_theta_specparam_auc;
        results{end+1} = run_test(trials, spec, 'baseline_subtracted', {}, "two-stage"); %#ok<SAGROW>
        results{end+1} = run_test(trials, spec, 'delay_theta_specparam_auc', ...
                                  {'cue_baseline_theta_specparam_auc'}, "two-stage"); %#ok<SAGROW>
        results{end+1} = run_test(trials, spec, 'cue_baseline_theta_specparam_auc', {}, "two-stage"); %#ok<SAGROW>
        slopes_delay = two_stage(trials, 'items_correct', 'delay_theta_specparam_auc', set_size_term, {}, spec.min_trials);
        slopes_subtracted = two_stage(trials, 'items_correct', 'baseline_subtracted', set_size_term, {}, spec.min_trials);
        paired = innerjoin(slopes_delay(:, {'participant', 'slope'}), slopes_subtracted(:, {'participant', 'slope'}), ...
                           'Keys', 'participant');
        results{end+1} = labelled(summarize_effects(paired.slope_left - paired.slope_right), spec, ...
                                  "slope(delay) - slope(delay - cue)", "paired slope difference"); %#ok<SAGROW>

        % C: good - poor
        for column = {'delay_theta_specparam', 'delay_theta_specparam_auc', 'baseline_subtracted'}
            binned = good_minus_poor(trials, column{1}, exp_num);
            results{end+1} = labelled(summarize_effects(binned.difference), spec, string(column{1}), "good - poor"); %#ok<SAGROW>
        end

        % D: participants without a Welch theta peak
        [has_peak, participants] = welch_theta_peaks(cfg, spectra, trials);
        slopes = two_stage(trials, 'items_correct', 'delay_theta_specparam', set_size_term, {}, spec.min_trials);
        without_peak = ~ismember(slopes.participant, participants(has_peak));
        results{end+1} = labelled(summarize_effects(slopes.slope(without_peak)), spec, "delay_theta_specparam", ...
            sprintf("participants without a Welch theta peak (%d of %d have one)", nnz(has_peak), numel(has_peak))); %#ok<SAGROW>
        if estimator == ESTIMATORS(1)            % same trials for every estimator; s12 reuses this list
            welch_peaks{end+1} = table(repmat(exp_num, numel(participants), 1), participants, has_peak, ...
                'VariableNames', {'experiment', 'participant', 'has_welch_theta_peak'}); %#ok<SAGROW>
        end

        % D (continued): van Engen et al.'s own theta-peak group, and the rest
        [in_their_group, in_comparison] = vanengen_groups(cfg, exp_num, slopes.participant);
        for group = [true, false]
            members = (group & in_their_group) | (~group & in_comparison);
            results{end+1} = labelled(summarize_effects(slopes.slope(members)), spec, ...
                "delay_theta_specparam", "van Engen theta group: " + string(group)); %#ok<SAGROW>
        end

        % F: is the theta effect alpha leaking through frequency smoothing?
        results{end+1} = run_test(trials, spec, 'delay_alpha_specparam', {}, "two-stage"); %#ok<SAGROW>
        results{end+1} = run_test(trials, spec, 'delay_theta_specparam', {'delay_alpha_specparam'}, "two-stage"); %#ok<SAGROW>
        results{end+1} = run_test(trials, spec, 'delay_low_theta_specparam', {}, "two-stage"); %#ok<SAGROW>

        % E: agreement with Morlet
        for measure = ["uncorrected", "specparam"]
            r = within_person_correlation(trials, char("delay_theta_" + measure), char("morlet_theta_" + measure));
            results{end+1} = labelled(summarize_effects(atanh(r)), spec, ...
                "r(" + estimator + ", Morlet) theta " + measure + ", Fisher z", "within-person correlation"); %#ok<SAGROW>
        end

        % G: is the slope lost with this estimator lost at the correction step?
        reduction = struct();
        for measure = ["uncorrected", "specparam"]
            morlet_slopes = two_stage(trials, 'items_correct', char("morlet_theta_" + measure), set_size_term, {}, spec.min_trials);
            fourier_slopes = two_stage(trials, 'items_correct', char("delay_theta_" + measure), set_size_term, {}, spec.min_trials);
            assert(isequal(morlet_slopes.participant, fourier_slopes.participant), 's11: participants differ between estimators');
            reduction.(measure) = morlet_slopes.slope - fourier_slopes.slope;
            results{end+1} = labelled(summarize_effects(reduction.(measure)), spec, ...
                "slope(Morlet) - slope(" + estimator + "), theta " + measure, "paired slope difference"); %#ok<SAGROW>
        end
        results{end+1} = labelled(summarize_effects(reduction.specparam - reduction.uncorrected), spec, ...
            "slope reduction, theta specparam - uncorrected", "estimator x correction"); %#ok<SAGROW>

        fit_quality{end+1} = table(exp_num, estimator, median(trials.delay_r_squared, 'omitnan'), ...
            median(trials.cue_baseline_r_squared, 'omitnan'), 'VariableNames', ...
            {'experiment', 'estimator', 'median_r_squared_delay', 'median_r_squared_cue'}); %#ok<SAGROW>
    end
end
write_results(vertcat(results{:}), cfg, 'fourier_check');
write_results(vertcat(fit_quality{:}), cfg, 'fourier_fit_quality');
writetable(vertcat(welch_peaks{:}), fullfile(cfg.results_dir, 'welch_theta_peaks.csv'));


function compute_spectra(cfg, exp_num, windows, estimators, multitaper, welch_segment_ms, spectra_file)
% Per trial and window, Fourier power under each estimator; and per-trial
% Welch spectra over the whole epoch. F3/F4/Fz power averaged; window spectra
% log10, Welch spectra linear.
exp_cfg = cfg.exp(exp_num);
participants = list_participants(exp_cfg);
keys = cell(numel(participants), 1);
window_power = cell(numel(participants), numel(windows), numel(estimators));
welch_power = cell(numel(participants), 1);
for i = 1:numel(participants)
    loaded = load(segmented_file(exp_cfg, participants(i)), 'eeg');
    eeg = loaded.eeg;
    [~, channel_index] = ismember(cfg.frontal_channels, eeg.chanLabels);
    has_eeg = ~isnan(eeg.data(:, :, 1, 1));
    [condition, trial_slot] = find(has_eeg);
    frontal = permute(eeg.data(:, :, channel_index, :), [4 1 2 3]);        % time x condition x slot x channel
    frontal = reshape(frontal, size(frontal, 1), [], numel(channel_index)); % time x trial x channel
    frontal = frontal(:, has_eeg(:), :);

    for w = 1:numel(windows)
        in_window = eeg.time_long >= windows(w).ms(1) & eeg.time_long <= windows(w).ms(2);
        segment = frontal(in_window, :, :);
        for e = 1:numel(estimators)
            tapers = estimator_tapers(estimators(e), size(segment, 1), cfg.sampling_rate, multitaper);
            [power, fft_freqs] = tapered_power(segment, cfg.sampling_rate, tapers);
            window_power{i, w, e} = log10(mean(power, 3))';                % trials x freqs
        end
    end
    segment_samples = round(welch_segment_ms / 1000 * cfg.sampling_rate);
    [power, welch_freqs] = welch_power_spectra(frontal, segment_samples, cfg.sampling_rate);
    welch_power{i} = mean(power, 3)';                                      % linear power, trials x freqs

    keys{i} = table(repmat(participants(i), numel(condition), 1), condition, trial_slot, ...
                    'VariableNames', {'participant', 'condition', 'trial_slot'});
    fprintf('Exp %d participant %2d: %d trials\n', exp_num, participants(i), numel(condition));
end
trial_keys = vertcat(keys{:});
log_power = struct();
for e = 1:numel(estimators)
    for w = 1:numel(windows)
        log_power.(estimators(e)).(windows(w).name) = vertcat(window_power{:, w, e});
    end
end
welch_linear_power = vertcat(welch_power{:});
save(spectra_file, 'trial_keys', 'log_power', 'fft_freqs', 'welch_linear_power', 'welch_freqs', '-v7.3');
end


function tapers = estimator_tapers(estimator, n, sampling_rate, multitaper)
% Columns are unit-energy tapers of length n.
switch estimator
    case "hann"
        tapers = 0.5 - 0.5 * cos(2 * pi * (0:n - 1)' / (n - 1));
        tapers = tapers / norm(tapers);
    case "multitaper"
        tapers = slepian_tapers(n, multitaper.half_bandwidth / sampling_rate, multitaper.count);
    case "slepian1"
        tapers = slepian_tapers(n, multitaper.half_bandwidth / sampling_rate, 1);
    otherwise
        error('s11:estimator', 'Unknown estimator ''%s''.', estimator);
end
end


function tapers = slepian_tapers(n, half_bandwidth, count)
% Discrete prolate spheroidal (Slepian) sequences: the eigenvectors of the
% standard symmetric tridiagonal matrix (Percival & Walden, 1993) with the
% largest eigenvalues. half_bandwidth is in cycles per sample.
index = (0:n - 1)';
main_diagonal = ((n - 1 - 2 * index) / 2) .^ 2 * cos(2 * pi * half_bandwidth);
off_diagonal = index(2:end) .* (n - index(2:end)) / 2;
matrix = diag(main_diagonal) + diag(off_diagonal, 1) + diag(off_diagonal, -1);
[vectors, values] = eig(matrix);
[~, order] = sort(diag(values), 'descend');
tapers = vectors(:, order(1:count));
for k = 1:count   % sign convention: positive mean (even tapers) or positive first lobe
    if sum(tapers(:, k)) < 0 || (abs(sum(tapers(:, k))) < 1e-8 && tapers(find(abs(tapers(:, k)) > 1e-6, 1), k) < 0)
        tapers(:, k) = -tapers(:, k);
    end
end
end


function [power, freqs] = tapered_power(data, sampling_rate, tapers)
% One-sided power spectral density, averaged over tapers. data: time x trials x channels.
n = size(data, 1);
n_freqs = floor(n / 2) + 1;
data = data - mean(data, 1);
power = 0;
for k = 1:size(tapers, 2)
    spectrum = fft(data .* tapers(:, k), [], 1);
    power = power + abs(spectrum(1:n_freqs, :, :)) .^ 2 / size(tapers, 2);
end
power = power / sampling_rate;
power(2:end - 1, :, :) = 2 * power(2:end - 1, :, :);
freqs = (0:n_freqs - 1)' * sampling_rate / n;
end


function [power, freqs] = welch_power_spectra(data, segment_samples, sampling_rate)
% Welch: mean Hann-tapered power over non-overlapping segments. data: time x trials x channels.
taper = 0.5 - 0.5 * cos(2 * pi * (0:segment_samples - 1)' / (segment_samples - 1));
taper = taper / norm(taper);
n_segments = floor(size(data, 1) / segment_samples);
power = 0;
for s = 1:n_segments
    rows = (s - 1) * segment_samples + (1:segment_samples);
    [segment_power, freqs] = tapered_power(data(rows, :, :), sampling_rate, taper);
    power = power + segment_power / n_segments;
end
end


function trials = usable_trials(cfg, exp_num)
% The trial table with load_trials's exclusions (published participants,
% artifact-free, one click per item, items-correct code).
trials = readtable(output_file(cfg, 'trial_table', exp_num));
is_usable = trials.artifact_flag == 0 & trials.clicks_match_set_size & trials.items_correct >= 0 ...
          & ismember(trials.participant, cfg.exp(exp_num).published_participants);
trials = trials(is_usable, :);
end


function measures = fit_window(cfg, spectra, estimator, window, cache_dir, exp_num, low_theta_band)
% specparam on every trial's spectrum at its native frequencies, 2-40 Hz;
% theta measures as in s03 (band mean and AUC of the residual, 4-7 Hz), plus
% the residual band mean over alpha (8-12 Hz) and low theta (low_theta_band).
in_range = spectra.fft_freqs >= cfg.specparam.fit_range(1) & spectra.fft_freqs <= cfg.specparam.fit_range(2);
freqs = spectra.fft_freqs(in_range)';
fit_cfg = cfg;
fit_cfg.freqs = freqs;                       % evenly spaced already, so no interpolation
fit_cfg.specparam.fit_freqs = freqs;
log_power = spectra.log_power.(estimator).(window)(:, in_range);

participants = unique(spectra.trial_keys.participant);
fits = cell(numel(participants), 1);
for i = 1:numel(participants)
    cache_file = fullfile(cache_dir, sprintf('e%d_%s_participant%02d.mat', exp_num, window, participants(i)));
    if isfile(cache_file)
        cached = load(cache_file, 'person_fits');
        fits{i} = cached.person_fits;
        continue
    end
    person_fits = fit_specparam(log_power(spectra.trial_keys.participant == participants(i), :), fit_cfg);
    save(cache_file, 'person_fits');
    fits{i} = person_fits;
    fprintf('Exp %d %s %s participant %2d: %d trials fitted\n', exp_num, estimator, window, ...
            participants(i), height(person_fits));
end
fits = vertcat(fits{:});

residual = log_power - aperiodic_line(fits, freqs);
in_theta = freqs >= cfg.theta_band(1) & freqs <= cfg.theta_band(2);
measures = spectra.trial_keys;
measures.theta_uncorrected = mean(log_power(:, in_theta), 2);
measures.theta_specparam = mean(residual(:, in_theta), 2);
measures.theta_specparam_auc = trapz(freqs(in_theta), residual(:, in_theta), 2);
measures.alpha_specparam = band_mean(residual, freqs, cfg.alpha_band);
measures.low_theta_specparam = band_mean(residual, freqs, low_theta_band);
measures.r_squared = fits.r_squared;
end


function [has_peak, participants] = welch_theta_peaks(cfg, spectra, trials)
% specparam on each participant's mean Welch spectrum over the analysed trials.
keys = {'participant', 'condition', 'trial_slot'};
[~, row] = ismember(trials(:, keys), spectra.trial_keys(:, keys));
in_range = spectra.welch_freqs >= cfg.specparam.fit_range(1) & spectra.welch_freqs <= cfg.specparam.fit_range(2);
freqs = spectra.welch_freqs(in_range)';
participants = unique(trials.participant);
mean_log_power = zeros(numel(participants), numel(freqs));
for i = 1:numel(participants)
    own = row(trials.participant == participants(i));
    mean_log_power(i, :) = log10(mean(spectra.welch_linear_power(own, in_range), 1));
end
fit_cfg = cfg;
fit_cfg.freqs = freqs;
fit_cfg.specparam.fit_freqs = freqs;
fits = fit_specparam(mean_log_power, fit_cfg);
has_peak = fits.has_theta_peak;
end


function r = within_person_correlation(trials, column_a, column_b)
participants = unique(trials.participant);
r = nan(numel(participants), 1);
for i = 1:numel(participants)
    own = trials(trials.participant == participants(i), :);
    r(i) = corr(own.(column_a), own.(column_b), 'Rows', 'complete');
end
end


function result = labelled(result, spec, predictor, test)
result = add_labels(result, 'experiment', spec.exp_num, 'estimator', spec.estimator, ...
                    'predictor', string(predictor), 'covariates', "", 'test', string(test));
end


function result = run_test(trials, spec, predictor, covariates, label)
% Two-stage test of items correct on one predictor, covariates partialled out.
slopes = two_stage(trials, 'items_correct', predictor, spec.set_size_term, covariates, spec.min_trials);
result = add_labels(summarize_effects(slopes.slope), 'experiment', spec.exp_num, 'estimator', spec.estimator, ...
    'predictor', string(predictor), 'covariates', string(strjoin(covariates, ' + ')), 'test', label);
end
