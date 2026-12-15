%% s07_prearray_theta.m
% Step 7. Pre-array theta, and what van Engen et al.'s baseline subtraction does.
%
% Adam et al. (2018) report that frontal theta 500-100 ms before the memory
% array predicts performance, and that the effect "persisted" into the delay.
% Van Engen et al.'s measure is delay theta MINUS theta over the whole cue
% period (-1100 to 0 ms), per trial. If cue-period theta also predicts
% accuracy, that subtraction removes part of the effect.
% Primary specification throughout (published participants; Exp 1 set sizes
% 3 and 6 with a set-size factor). Windows are defined in config.m.
%
%   A  Pre-array theta -> accuracy: two-stage, binomial GLMM, good - poor;
%      Adam's text window (-500 to -100 ms) and his Figure 6 window (-500 to 0).
%   B  Shared or separate? Within-person correlation of pre-array and delay
%      theta; delay theta with pre-array theta partialled out, and vice versa.
%   C  Van Engen's measure: cue-baseline theta alone, and delay minus cue
%      baseline (specparam AUC, as in their code, and band mean).
%   D  Experiment x interval. Per participant, delay slope minus pre-array
%      slope (corrected theta). One-sample t within each experiment, and a
%      Welch t of that difference between experiments: the interaction.
%   E  Van Engen's R^2 exclusion: delay and pre-array theta with trials whose
%      specparam R^2 is more than cfg.vanengen_r2_exclusion_sd SDs below the
%      mean of their participant x condition (in that window's fit) removed
%      (exclude_poor_fits). Diagnostics: share
%      of trials removed, within-person r(R^2, corrected theta), and the mean
%      within-person z of theta and accuracy on the removed trials.
%   G  Van Engen's choices combined: delay - cue baseline (AUC), trials
%      excluded on the R^2 of either fit, tested by good - poor (their
%      comparison) and two-stage. Then the same without the baseline
%      subtraction (delay AUC alone), to show which choice removes the effect.
%   H  Why the baseline subtraction weakens the delay effect: cue baseline
%      alone, delay with cue baseline as a covariate instead of subtracted,
%      within-person r(cue, delay), and the variance the subtraction adds.
%   F  Both experiments pooled. Corrected-theta slopes from both experiments
%      in one one-sample t, per window; and a Welch t of Exp 1 vs Exp 2.
%
% Output: output/results/prearray_theta (.csv, .txt),
%         output/results/experiment_by_interval (.csv, .txt),
%         output/results/pooled_experiments (.csv, .txt),
%         output/results/r2_exclusion_diagnostics (.csv, .txt),
%         output/results/baseline_mechanism (.csv, .txt)

cfg = config();
WINDOWS = {'delay', 'prearray', 'prearray_0ms', 'cue_baseline'};
MEASURES = {'theta_uncorrected', 'theta_specparam', 'theta_specparam_auc', 'r_squared'};
results = {};
exclusion_diagnostics = {};
mechanism = {};
interval_difference = cell(1, numel(cfg.exp));   % per participant, delay slope - pre-array slope
POOLED_WINDOWS = ["delay", "prearray"];
pooled_slopes = cell(numel(POOLED_WINDOWS), numel(cfg.exp));   % window x experiment
for exp_num = 1:numel(cfg.exp)
    [trials, set_size_term] = primary_trials(trials_in_windows(cfg, exp_num, WINDOWS, MEASURES), exp_num);
    all_sizes = trials_in_windows(cfg, exp_num, WINDOWS, MEASURES);     % for the binned comparison
    spec = struct('exp_num', exp_num, 'set_size_term', set_size_term, ...
                  'min_trials', cfg.min_trials_per_participant);

    % A: pre-array theta
    for window = ["prearray", "prearray_0ms"]
        for measure = ["theta_uncorrected", "theta_specparam"]
            column = char(window + "_" + measure);
            results{end+1} = run_test(trials, spec, column, {}, "two-stage"); %#ok<SAGROW>
            binned = good_minus_poor(all_sizes, column, exp_num);
            results{end+1} = add_labels(summarize_effects(binned.difference), 'experiment', exp_num, ...
                'predictor', string(column), 'covariates', "", 'test', "good - poor"); %#ok<SAGROW>
        end
        column = char(window + "_theta_specparam");
        results{end+1} = add_labels(binomial_glmm(trials, exp_num, column), 'experiment', exp_num, ...
            'predictor', string(column), 'covariates', "", 'test', "binomial GLMM"); %#ok<SAGROW>
    end

    % B: is the delay effect the pre-array effect carried forward?
    r = within_person_correlation(trials, 'prearray_theta_specparam', 'delay_theta_specparam');
    results{end+1} = add_labels(summarize_effects(atanh(r)), 'experiment', exp_num, ...
        'predictor', "r(pre-array, delay), Fisher z", 'covariates', "", 'test', "within-person correlation"); %#ok<SAGROW>
    results{end+1} = run_test(trials, spec, 'delay_theta_specparam', {'prearray_theta_specparam'}, "two-stage"); %#ok<SAGROW>
    results{end+1} = run_test(trials, spec, 'prearray_theta_specparam', {'delay_theta_specparam'}, "two-stage"); %#ok<SAGROW>
    results{end+1} = add_labels(binomial_glmm(trials, exp_num, 'delay_theta_specparam', {'prearray_theta_specparam'}), ...
        'experiment', exp_num, 'predictor', "delay_theta_specparam", ...
        'covariates', "prearray_theta_specparam", 'test', "binomial GLMM"); %#ok<SAGROW>

    % C: van Engen et al.'s baseline-subtracted measure
    trials.vanengen_theta_auc = trials.delay_theta_specparam_auc - trials.cue_baseline_theta_specparam_auc;
    trials.vanengen_theta_mean = trials.delay_theta_specparam - trials.cue_baseline_theta_specparam;
    all_sizes.vanengen_theta_auc = all_sizes.delay_theta_specparam_auc - all_sizes.cue_baseline_theta_specparam_auc;
    for column = {'cue_baseline_theta_specparam', 'delay_theta_specparam_auc', ...
                  'prearray_theta_specparam_auc', 'vanengen_theta_auc', 'vanengen_theta_mean'}
        results{end+1} = run_test(trials, spec, column{1}, {}, "two-stage"); %#ok<SAGROW>
    end
    binned = good_minus_poor(all_sizes, 'vanengen_theta_auc', exp_num);
    results{end+1} = add_labels(summarize_effects(binned.difference), 'experiment', exp_num, ...
        'predictor', "vanengen_theta_auc", 'covariates', "", 'test', "good - poor"); %#ok<SAGROW>

    % H: why the baseline subtraction weakens the delay effect
    for measure = ["theta_specparam_auc", "theta_specparam"]
        mechanism{end+1} = add_labels(baseline_mechanism(trials, spec, measure), ...
            'experiment', exp_num, 'measure', measure); %#ok<SAGROW>
    end

    % D: does the delay effect differ from the pre-array effect?
    interval_difference{exp_num} = slope_difference(trials, spec, ...
        'delay_theta_specparam', 'prearray_theta_specparam');

    % E: van Engen et al.'s R^2 exclusion
    for window = ["delay", "prearray"]
        well_fit = exclude_poor_fits(trials, trials.(window + "_r_squared"), exp_num, ...
                                     cfg.vanengen_r2_exclusion_sd);
        for measure = ["theta_specparam", "theta_uncorrected"]
            results{end+1} = run_test(trials(well_fit, :), spec, char(window + "_" + measure), {}, ...
                                      "two-stage, R2 exclusion"); %#ok<SAGROW>
        end
        exclusion_diagnostics{end+1} = add_labels(describe_exclusion(trials, window, well_fit), ...
            'experiment', exp_num, 'window', window); %#ok<SAGROW>
    end

    % G: van Engen et al.'s choices combined (peak restriction is assessed by power, s05)
    well_fit = exclude_poor_fits(trials, trials.delay_r_squared, exp_num, cfg.vanengen_r2_exclusion_sd) ...
             & exclude_poor_fits(trials, trials.cue_baseline_r_squared, exp_num, cfg.vanengen_r2_exclusion_sd);
    combined = trials(well_fit, :);
    for column = ["vanengen_theta_auc", "delay_theta_specparam_auc"]
        results{end+1} = run_test(combined, spec, char(column), {}, "two-stage, combined"); %#ok<SAGROW>
        binned = good_minus_poor(combined, char(column), exp_num);
        results{end+1} = add_labels(summarize_effects(binned.difference), 'experiment', exp_num, ...
            'predictor', column, 'covariates', "", 'test', "good - poor, combined"); %#ok<SAGROW>
    end

    % F: slopes kept for pooling across experiments
    for w = 1:numel(POOLED_WINDOWS)
        slopes = two_stage(trials, 'items_correct', char(POOLED_WINDOWS(w) + "_theta_specparam"), ...
                           spec.set_size_term, {}, spec.min_trials);
        pooled_slopes{w, exp_num} = slopes.slope;
    end
end
write_results(vertcat(results{:}), cfg, 'prearray_theta');
write_results(experiment_by_interval(interval_difference), cfg, 'experiment_by_interval');
write_results(pooled_experiments(pooled_slopes, POOLED_WINDOWS), cfg, 'pooled_experiments');
write_results(vertcat(exclusion_diagnostics{:}), cfg, 'r2_exclusion_diagnostics');
write_results(vertcat(mechanism{:}), cfg, 'baseline_mechanism');


function result = baseline_mechanism(trials, spec, measure)
% Two ways a per-trial baseline subtraction can weaken a delay effect: the
% baseline itself predicts accuracy (subtracting removes signal), or it adds
% noise (a difference score of weakly correlated terms is less reliable).
% Rows: cue baseline alone; delay alone; delay - cue; delay with cue as a
% covariate (adjusts for baseline without adding its noise); within-person
% r(cue, delay) as Fisher z; var(delay - cue) / var(delay) per participant;
% and the paired difference between the delay and delay - cue slopes.
delay_column = char("delay_" + measure);
cue_column = char("cue_baseline_" + measure);
trials.baseline_subtracted = trials.(delay_column) - trials.(cue_column);
rows = {run_test(trials, spec, cue_column, {}, "two-stage"), ...
        run_test(trials, spec, delay_column, {}, "two-stage"), ...
        run_test(trials, spec, 'baseline_subtracted', {}, "two-stage"), ...
        run_test(trials, spec, delay_column, {cue_column}, "two-stage")};
r = within_person_correlation(trials, cue_column, delay_column);
rows{end+1} = add_labels(summarize_effects(atanh(r)), 'experiment', spec.exp_num, ...
    'predictor', "r(cue baseline, delay), Fisher z", 'covariates', "", 'test', "within-person correlation");
variance_ratio = splitapply(@(delay, subtracted) var(subtracted, 'omitnan') / var(delay, 'omitnan'), ...
    trials.(delay_column), trials.baseline_subtracted, findgroups(trials.participant));
rows{end+1} = add_labels(summarize_effects(variance_ratio - 1), 'experiment', spec.exp_num, ...
    'predictor', "var(delay - cue) / var(delay) - 1", 'covariates', "", 'test', "variance ratio");
% Did the subtraction reduce the slope? Paired test of each participant's slope
% on delay theta alone minus their slope on the baseline-subtracted measure.
reduction = slope_difference(trials, spec, delay_column, 'baseline_subtracted');
rows{end+1} = add_labels(summarize_effects(reduction), 'experiment', spec.exp_num, ...
    'predictor', "slope(delay) - slope(delay - cue)", 'covariates', "", 'test', "paired slope difference");
result = removevars(vertcat(rows{:}), 'experiment');
end


function trials = trials_in_windows(cfg, exp_num, windows, measures)
% One row per usable trial, with each measure from each window as <window>_<measure>.
keys = {'participant', 'condition', 'trial_slot'};
trials = [];
for w = 1:numel(windows)
    window_trials = load_trials(cfg, exp_num, 'published', windows{w});
    renamed = strcat(windows{w}, '_', measures);
    window_trials = renamevars(window_trials, measures, renamed);
    if isempty(trials)
        trials = window_trials;
    else
        trials = innerjoin(trials, window_trials(:, [keys, renamed]), 'Keys', keys);
    end
end
end


function diagnostics = describe_exclusion(trials, window, well_fit)
% What the R^2 exclusion removes. r: within-person correlation of R^2 with
% corrected theta (mean r; p from a one-sample t on Fisher z). Theta and
% accuracy of removed trials as within-person z (accuracy z-scored within
% participant and set size, so set size cannot masquerade as accuracy).
r2_column = char(window + "_r_squared");
theta_column = char(window + "_theta_specparam");
trials.removed = ~well_fit;
r = within_person_correlation(trials, r2_column, theta_column);
r_test = summarize_effects(atanh(r));
theta_z = zscore_within(trials.(theta_column), trials.participant);
accuracy_z = zscore_within(trials.items_correct, findgroups(trials.participant, trials.set_size));
diagnostics = table(height(trials), nnz(trials.removed), 100 * mean(trials.removed), ...
    mean(r), r_test.t, r_test.df, r_test.p, ...
    mean(theta_z(trials.removed), 'omitnan'), mean(accuracy_z(trials.removed), 'omitnan'), ...
    'VariableNames', {'n_trials', 'n_removed', 'percent_removed', 'mean_r_r2_theta', ...
    'r_t', 'r_df', 'r_p', 'removed_theta_z', 'removed_accuracy_z'});
end


function r = within_person_correlation(trials, column_a, column_b)
participants = unique(trials.participant);
r = nan(numel(participants), 1);
for i = 1:numel(participants)
    own = trials(trials.participant == participants(i), :);
    is_complete = ~isnan(own.(column_a)) & ~isnan(own.(column_b));
    r(i) = corr(own.(column_a)(is_complete), own.(column_b)(is_complete));
end
end


function result = run_test(trials, spec, predictor, covariates, label)
% Two-stage test of items correct on one predictor, covariates partialled out.
slopes = two_stage(trials, 'items_correct', predictor, spec.set_size_term, covariates, spec.min_trials);
result = add_labels(summarize_effects(slopes.slope), 'experiment', spec.exp_num, ...
    'predictor', string(predictor), 'covariates', string(strjoin(covariates, ' + ')), 'test', label);
end


function difference = slope_difference(trials, spec, predictor_a, predictor_b)
% Per participant: two-stage slope on predictor_a minus slope on predictor_b.
slopes_a = two_stage(trials, 'items_correct', predictor_a, spec.set_size_term, {}, spec.min_trials);
slopes_b = two_stage(trials, 'items_correct', predictor_b, spec.set_size_term, {}, spec.min_trials);
paired = innerjoin(slopes_a(:, {'participant', 'slope'}), slopes_b(:, {'participant', 'slope'}), ...
                   'Keys', 'participant');
difference = paired.slope_left - paired.slope_right;
end


function result = experiment_by_interval(interval_difference)
% Delay - pre-array slope difference within each experiment (one-sample t),
% and between experiments (Welch t): the experiment x interval interaction.
rows = cell(1, numel(interval_difference) + 1);
for exp_num = 1:numel(interval_difference)
    rows{exp_num} = summarize_effects(interval_difference{exp_num}, ...
        'comparison', sprintf("Exp %d: delay - pre-array", exp_num));
end
rows{end} = welch_comparison(interval_difference{1}, interval_difference{2}, ...
    "Exp 1 - Exp 2 (interaction, Welch)");
result = vertcat(rows{:});
end


function result = pooled_experiments(pooled_slopes, windows)
% Per window: slopes from both experiments in one one-sample t, and Exp 1 vs Exp 2 (Welch).
rows = cell(numel(windows), 2);
for w = 1:numel(windows)
    exp1 = pooled_slopes{w, 1};
    exp2 = pooled_slopes{w, 2};
    rows{w, 1} = add_labels(summarize_effects([exp1; exp2], 'comparison', "both experiments pooled"), ...
                            'window', windows(w));
    rows{w, 2} = add_labels(welch_comparison(exp1, exp2, "Exp 1 - Exp 2 (Welch)"), 'window', windows(w));
end
result = vertcat(rows{:});
end
