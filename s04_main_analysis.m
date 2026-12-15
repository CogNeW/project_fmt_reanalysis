%% s04_main_analysis.m
% Step 4. Does delay-period frontal theta predict how many items are recalled?
%
% Predictor: specparam-corrected frontal theta (s03). Published participant sets.
%   A  Two-stage (primary). For each participant, items correct ~ z(theta)
%      (Exp 1: set sizes 3 and 6, plus a set-size factor); then a one-sample
%      t-test of the slopes.
%   B  Binomial GLMM (check). Items correct out of set size ~ z(theta)
%      [+ set size] + (1 + z(theta) | participant), theta z-scored within participant.
%   C  Good minus poor, binned (the comparison with Adam et al., 2018).
% A and C are repeated with uncorrected theta for reference.
%   D  Behavior: items correct and retained trials per participant, by set size.
%   E  Influence of single participants on the primary test (corrected theta,
%      retention and pre-array): Wilcoxon signed-rank test; leave-one-out
%      range of p and the most influential participant; and the test without
%      cfg.exp(e).sensitivity_exclusions (Exp 1 participant 24, whose
%      behaviour file is incomplete).
%
% Units: two-stage = items correct per within-person SD of theta (+ = more
% theta, more items); good - poor = log power (+ = Adam et al.'s direction);
% GLMM = log-odds of an item correct per within-person SD.
%
% Output: output/results/main_results.csv / .txt, main_participant_slopes.csv,
%         behavior.csv, influence (.csv, .txt)

cfg = config();
results = {};
participant_slopes = {};
behavior = {};
influence = {};
for exp_num = 1:numel(cfg.exp)
    all_trials = load_trials(cfg, exp_num);
    [trials, set_size_term] = primary_trials(all_trials, exp_num);

    for measure = ["theta_specparam", "theta_uncorrected"]
        slopes = two_stage(trials, 'items_correct', char(measure), set_size_term, {}, ...
                           cfg.min_trials_per_participant);
        results{end+1} = summarize_effects(slopes.slope, ...
            'experiment', exp_num, 'measure', measure, 'test', "two-stage"); %#ok<SAGROW>
        participant_slopes{end+1} = add_labels(slopes, 'experiment', exp_num, 'measure', measure); %#ok<SAGROW>

        binned = good_minus_poor(all_trials, char(measure), exp_num);
        results{end+1} = summarize_effects(binned.difference, ...
            'experiment', exp_num, 'measure', measure, 'test', "good - poor"); %#ok<SAGROW>
    end

    results{end+1} = add_labels(binomial_glmm(trials, exp_num, 'theta_specparam'), ...
        'experiment', exp_num, 'measure', "theta_specparam", 'test', "binomial GLMM"); %#ok<SAGROW>

    % D: behavior and trial counts
    for set_size = unique(all_trials.set_size)'
        behavior{end+1} = add_labels(describe_trials(all_trials(all_trials.set_size == set_size, :)), ...
            'experiment', exp_num, 'trials', string(set_size)); %#ok<SAGROW>
    end
    behavior{end+1} = add_labels(describe_trials(all_trials), 'experiment', exp_num, 'trials', "all"); %#ok<SAGROW>
    behavior{end+1} = add_labels(describe_trials(trials), 'experiment', exp_num, 'trials', "analysed"); %#ok<SAGROW>
end
write_results(vertcat(results{:}), cfg, 'main_results');

% E: influence of single participants (corrected theta, both windows)
for exp_num = 1:numel(cfg.exp)
    for window = ["delay", "prearray"]
        [trials, set_size_term] = primary_trials(load_trials(cfg, exp_num, 'published', char(window)), exp_num);
        slopes = two_stage(trials, 'items_correct', 'theta_specparam', set_size_term, {}, ...
                           cfg.min_trials_per_participant);
        influence{end+1} = add_labels(describe_influence(slopes, cfg.exp(exp_num).sensitivity_exclusions), ...
            'experiment', exp_num, 'window', window); %#ok<SAGROW>
    end
end
write_results(vertcat(influence{:}), cfg, 'influence');
writetable(vertcat(participant_slopes{:}), fullfile(cfg.results_dir, 'main_participant_slopes.csv'));
writetable(vertcat(behavior{:}), fullfile(cfg.results_dir, 'behavior.csv'));


function result = describe_influence(slopes, sensitivity_exclusions)
% Robustness of the one-sample t on participant slopes to any single participant.
all_participants = summarize_effects(slopes.slope);
p_wilcoxon = signrank(slopes.slope);
n = height(slopes);
p_leave_one_out = nan(n, 1);
for i = 1:n
    p_leave_one_out(i) = summarize_effects(slopes.slope([1:i-1, i+1:n])).p;
end
[~, most_influential] = max(abs(log(p_leave_one_out) - log(all_participants.p)));
slope_z = (slopes.slope - mean(slopes.slope)) / std(slopes.slope);
kept = ~ismember(slopes.participant, sensitivity_exclusions);
without_exclusions = summarize_effects(slopes.slope(kept));
result = table(all_participants.p, p_wilcoxon, min(p_leave_one_out), max(p_leave_one_out), ...
    slopes.participant(most_influential), slopes.slope(most_influential), slope_z(most_influential), ...
    p_leave_one_out(most_influential), without_exclusions.mean, without_exclusions.t, without_exclusions.df, ...
    without_exclusions.p, string(strjoin(string(sensitivity_exclusions), ' ')), 'VariableNames', ...
    {'p', 'p_wilcoxon', 'p_leave_one_out_min', 'p_leave_one_out_max', 'most_influential_participant', ...
     'most_influential_slope', 'most_influential_slope_z', 'p_without_most_influential', ...
     'mean_without_exclusions', 't_without_exclusions', 'df_without_exclusions', 'p_without_exclusions', ...
     'sensitivity_exclusions'});
end


function summary = describe_trials(trials)
% Items correct (mean and SD of participant means; mean within-participant SD,
% i.e. trial-to-trial variability) and trials per participant.
[participant_group, ~] = findgroups(trials.participant);
items_correct = splitapply(@mean, trials.items_correct, participant_group);
within_sd = splitapply(@std, trials.items_correct, participant_group);
n_trials = splitapply(@numel, trials.items_correct, participant_group);
summary = table(numel(n_trials), mean(items_correct), std(items_correct), mean(within_sd), ...
    mean(n_trials), std(n_trials), min(n_trials), max(n_trials), 'VariableNames', {'n_participants', ...
    'items_correct_mean', 'items_correct_sd', 'items_correct_within_sd', 'trials_mean', 'trials_sd', ...
    'trials_min', 'trials_max'});
end
