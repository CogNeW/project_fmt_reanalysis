%% s10_reviewer_checks.m
% Step 10. Checks raised in review of the draft. None changes the primary analysis.
% Primary specification throughout (published participants; Exp 1 set sizes
% 3 and 6 with a set-size factor).
%
%   A  Theta-peak criterion. Our automated criterion finds fewer peaks in Exp 2
%      than van Engen et al. (7 vs 17). Refit each participant's mean spectrum
%      with progressively more liberal specparam settings, count peaks, and
%      repeat the test in participants without a peak under each criterion.
%   B  Time on task and cued side. Slow drift (fatigue, impedance) could move
%      theta and accuracy together. Primary test with trial position in the
%      session, block, and cued side as covariates.
%   C  Van Engen's R^2 exclusion in detail: the slope, and whether removed
%      trials are lower in accuracy (one-sample t on each participant's mean
%      accuracy z over removed trials). The cut is one-sided, per participant x
%      condition, as in van Engen et al. (exclude_poor_fits).
%   D  Why the combined good - poor test has fewer participants: who falls
%      below good_minus_poor's minimum trials per bin after the exclusion.
%   E  Knee estimates. The knee fit (s08) changes the Exp 1 pre-array estimate
%      without changing R^2. Summarise the fitted knee parameters: the knee
%      frequency, knee^(1/exponent), and how often it is degenerate.
%   G  van Engen et al.'s own theta-peak participants (lib/vanengen_groups,
%      from their repository): the test within their theta group and within the
%      rest, and a Welch t test of the slopes between the two groups.
%   F  Shortened windows: delay 400-1300 ms (200 ms before the probe),
%      pre-array -500 to -300 ms (300 ms before the array), and delay
%      600-1500 ms (after the array-offset evoked response).
%
% Output: output/results/peak_criteria (.csv, .txt), drift_and_side,
%         r2_exclusion_detail, combined_bin_counts, knee_estimates, short_windows

cfg = config();
setup_fooof(cfg);
WINDOWS = ["delay", "prearray"];
% specparam settings for the mean-spectrum peak criterion, strictest (primary) first
PEAK_CRITERIA = struct('min_peak_height', {0.1, 0.05, 0.05, 0, 0}, ...
                       'peak_threshold',  {2.0, 2.0,  1.5,  1.5, 1.0});
peak_results = {};
drift_results = {};
exclusion_results = {};
bin_counts = {};
short_window_results = {};

for exp_num = 1:numel(cfg.exp)
    for window = WINDOWS
        [trials, set_size_term] = primary_trials( ...
            load_trials(cfg, exp_num, 'published', char(window)), exp_num);
        spec = struct('exp_num', exp_num, 'window', window, 'set_size_term', set_size_term, ...
                      'min_trials', cfg.min_trials_per_participant);
        slopes = two_stage(trials, 'items_correct', 'theta_specparam', set_size_term, {}, spec.min_trials);

        % G: van Engen et al.'s own theta-peak group (manually classified)
        [in_their_group, in_comparison] = vanengen_groups(cfg, exp_num, slopes.participant);
        for group = [true, false]
            members = (group & in_their_group) | (~group & in_comparison);
            peak_results{end+1} = add_labels(summarize_effects(slopes.slope(members)), ...
                'experiment', exp_num, 'window', window, 'min_peak_height', NaN, 'peak_threshold', NaN, ...
                'n_with_peak', nnz(in_their_group), ...
                'test', "van Engen theta group: " + string(group)); %#ok<SAGROW>
        end
        group_difference = welch_comparison(slopes.slope(in_their_group), slopes.slope(in_comparison), ...
                                            "van Engen theta group: true - false (Welch)");
        peak_results{end+1} = add_labels(renamevars(group_difference, 'comparison', 'test'), ...
            'experiment', exp_num, 'window', window, 'min_peak_height', NaN, 'peak_threshold', NaN, ...
            'n_with_peak', nnz(in_their_group)); %#ok<SAGROW>

        % A: peak criteria
        mean_spectra = participant_mean_spectra(cfg, exp_num, trials, window);
        for criterion = PEAK_CRITERIA
            criterion_cfg = cfg;
            criterion_cfg.specparam.min_peak_height = criterion.min_peak_height;
            criterion_cfg.specparam.peak_threshold = criterion.peak_threshold;
            fits = fit_specparam(mean_spectra.log_power, criterion_cfg);
            with_peak = mean_spectra.participant(fits.has_theta_peak);
            without_peak = ~ismember(slopes.participant, with_peak);
            peak_results{end+1} = add_labels(summarize_effects(slopes.slope(without_peak)), ...
                'experiment', exp_num, 'window', window, ...
                'min_peak_height', criterion.min_peak_height, 'peak_threshold', criterion.peak_threshold, ...
                'n_with_peak', numel(with_peak), 'test', "participants without a theta peak"); %#ok<SAGROW>
            peak_results{end+1} = add_labels(summarize_effects(slopes.slope(~without_peak)), ...
                'experiment', exp_num, 'window', window, ...
                'min_peak_height', criterion.min_peak_height, 'peak_threshold', criterion.peak_threshold, ...
                'n_with_peak', numel(with_peak), 'test', "participants with a theta peak"); %#ok<SAGROW>
        end

        % B: time on task and cued side
        trials.session_position = session_position(trials);
        trials.cued_side = double(trials.side == 2);
        for covariates = {{'session_position'}, {'block'}, {'cued_side'}, ...
                          {'session_position', 'cued_side'}}
            drift_results{end+1} = run_test(trials, spec, 'theta_specparam', covariates{1}); %#ok<SAGROW>
        end
        r = within_person_correlation(trials, 'session_position', 'theta_specparam');
        drift_results{end+1} = add_labels(summarize_effects(atanh(r)), 'experiment', exp_num, ...
            'window', window, 'predictor', "r(session position, theta), Fisher z", 'covariates', ""); %#ok<SAGROW>
        r = within_person_correlation(trials, 'session_position', 'items_correct');
        drift_results{end+1} = add_labels(summarize_effects(atanh(r)), 'experiment', exp_num, ...
            'window', window, 'predictor', "r(session position, items correct), Fisher z", 'covariates', ""); %#ok<SAGROW>

        % C: the R^2 exclusion in detail
        well_fit = exclude_poor_fits(trials, trials.r_squared, exp_num, cfg.vanengen_r2_exclusion_sd);
        exclusion_results{end+1} = add_labels(run_test(trials(well_fit, :), spec, 'theta_specparam', {}), ...
            'quantity', "slope after exclusion"); %#ok<SAGROW>
        accuracy_z = zscore_within(trials.items_correct, findgroups(trials.participant, trials.set_size));
        removed_accuracy = splitapply(@(z, removed) mean(z(removed)), accuracy_z, ~well_fit, ...
                                      findgroups(trials.participant));
        exclusion_results{end+1} = add_labels(summarize_effects(removed_accuracy), ...
            'experiment', exp_num, 'window', window, 'predictor', "", 'covariates', "", ...
            'quantity', "accuracy z of removed trials"); %#ok<SAGROW>
        theta_z = zscore_within(trials.theta_specparam, trials.participant);
        removed_theta = splitapply(@(z, removed) mean(z(removed)), theta_z, ~well_fit, ...
                                   findgroups(trials.participant));
        exclusion_results{end+1} = add_labels(summarize_effects(removed_theta), ...
            'experiment', exp_num, 'window', window, 'predictor', "", 'covariates', "", ...
            'quantity', "theta z of removed trials"); %#ok<SAGROW>

        % F: shortened window
        short_window = window + "_short";
        short_trials = primary_trials(load_trials(cfg, exp_num, 'published', char(short_window)), exp_num);
        short_spec = spec;
        short_spec.window = short_window;
        short_window_results{end+1} = run_test(short_trials, short_spec, 'theta_specparam', {}); %#ok<SAGROW>
    end

    % F (continued): a delay window that starts after the array-offset evoked response
    late_trials = primary_trials(load_trials(cfg, exp_num, 'published', 'delay_late'), exp_num);
    late_spec = struct('exp_num', exp_num, 'window', "delay_late", 'set_size_term', set_size_term, ...
                       'min_trials', cfg.min_trials_per_participant);
    short_window_results{end+1} = run_test(late_trials, late_spec, 'theta_specparam', {}); %#ok<SAGROW>

    % D: participants in the combined good - poor test (as in s07 G)
    bin_counts{end+1} = combined_bin_counts(cfg, exp_num); %#ok<SAGROW>
end
write_results(vertcat(peak_results{:}), cfg, 'peak_criteria');
write_results(vertcat(drift_results{:}), cfg, 'drift_and_side');
write_results(vertcat(exclusion_results{:}), cfg, 'r2_exclusion_detail');
write_results(vertcat(bin_counts{:}), cfg, 'combined_bin_counts');
write_results(knee_estimates(cfg), cfg, 'knee_estimates');
write_results(vertcat(short_window_results{:}), cfg, 'short_windows');


function mean_spectra = participant_mean_spectra(cfg, exp_num, trials, window)
% Each participant's mean spectrum over the analysed trials: mean linear power,
% then log10 (fit_specparam converts back to linear power before fitting).
spectra = load(output_file(cfg, 'spectra', exp_num, char(window)), 'trial_keys', 'log_power');
keys = {'participant', 'condition', 'trial_slot'};
[~, row] = ismember(trials(:, keys), spectra.trial_keys(:, keys));
log_power = spectra.log_power(row, :);
participant = unique(trials.participant);
mean_log_power = zeros(numel(participant), numel(cfg.freqs));
for i = 1:numel(participant)
    own = trials.participant == participant(i);
    mean_log_power(i, :) = log10(mean(10 .^ log_power(own, :), 1));
end
mean_spectra = struct('participant', participant, 'log_power', mean_log_power);
end


function position = session_position(trials)
% Order of each trial in its participant's session, by block then trial number.
position = nan(height(trials), 1);
for person = unique(trials.participant)'
    own = find(trials.participant == person);
    [~, order] = sortrows([trials.block(own), trials.trial(own)]);
    position(own(order)) = 1:numel(own);
end
end


function result = combined_bin_counts(cfg, exp_num)
% Good and poor trial counts per participant in s07 G's combined analysis
% (delay and cue-baseline R^2 exclusions), and whether each enters good - poor.
delay = load_trials(cfg, exp_num, 'published', 'delay');
cue = load_trials(cfg, exp_num, 'published', 'cue_baseline');
keys = {'participant', 'condition', 'trial_slot'};
cue = renamevars(cue(:, [keys, {'r_squared'}]), 'r_squared', 'cue_r_squared');
trials = primary_trials(innerjoin(delay, cue, 'Keys', keys), exp_num);
well_fit = exclude_poor_fits(trials, trials.r_squared, exp_num, cfg.vanengen_r2_exclusion_sd) ...
         & exclude_poor_fits(trials, trials.cue_r_squared, exp_num, cfg.vanengen_r2_exclusion_sd);
trials = trials(well_fit, :);
participant = unique(trials.participant);
n_poor = splitapply(@(n) nnz(n <= 2), trials.items_correct, findgroups(trials.participant));
n_good = splitapply(@(n) nnz(n >= 4), trials.items_correct, findgroups(trials.participant));
included = ismember(participant, good_minus_poor(trials, 'theta_specparam_auc', exp_num).participant);
result = add_labels(table(participant, n_poor, n_good, included), 'experiment', exp_num);
if exp_num == 1   % Exp 1 bins are median splits, so the 0-2 / 4-6 counts do not apply
    result.n_poor(:) = NaN;
    result.n_good(:) = NaN;
end
result = result(~result.included, :);   % only the participants left out
end


function result = knee_estimates(cfg)
% Knee fits cached by s08: knee parameter and knee frequency, knee^(1/exponent).
% A knee at or below zero, or a knee frequency outside the fit range, means the
% knee is not doing what a knee is for.
cache_dir = fullfile(cfg.output_dir, 'fooof_cache_sensitivity');
rows = {};
for exp_num = 1:numel(cfg.exp)
    for window = ["delay", "prearray"]
        files = dir(fullfile(cache_dir, sprintf('e%d_%s_knee_2-40_participant*.mat', exp_num, window)));
        fits = cell(numel(files), 1);
        for f = 1:numel(files)
            cached = load(fullfile(files(f).folder, files(f).name), 'person_fits');
            fits{f} = cached.person_fits;
        end
        fits = vertcat(fits{:});
        fits = fits(~isnan(fits.aperiodic_offset), :);
        knee_freq = fits.aperiodic_knee .^ (1 ./ fits.aperiodic_exponent);
        knee_freq(fits.aperiodic_knee <= 0) = NaN;
        rows{end+1} = table(exp_num, window, height(fits), median(fits.aperiodic_knee), ...
            100 * mean(fits.aperiodic_knee <= 1e-3), median(knee_freq, 'omitnan'), ...
            100 * mean(knee_freq > cfg.specparam.fit_range(2) | isnan(knee_freq)), ...
            median(fits.aperiodic_exponent), ...
            'VariableNames', {'experiment', 'window', 'n_fits', 'median_knee', ...
            'percent_knee_near_zero', 'median_knee_freq_hz', 'percent_knee_freq_outside_fit', ...
            'median_exponent'}); %#ok<AGROW>
    end
end
result = vertcat(rows{:});
end


function r = within_person_correlation(trials, column_a, column_b)
participants = unique(trials.participant);
r = nan(numel(participants), 1);
for i = 1:numel(participants)
    own = trials(trials.participant == participants(i), :);
    r(i) = corr(own.(column_a), own.(column_b), 'Rows', 'complete');
end
end


function result = run_test(trials, spec, predictor, covariates)
% Two-stage test of items correct on one predictor, covariates partialled out.
slopes = two_stage(trials, 'items_correct', predictor, spec.set_size_term, covariates, spec.min_trials);
result = add_labels(summarize_effects(slopes.slope), 'experiment', spec.exp_num, ...
    'window', spec.window, 'predictor', string(predictor), 'covariates', string(strjoin(covariates, ' + ')));
end
