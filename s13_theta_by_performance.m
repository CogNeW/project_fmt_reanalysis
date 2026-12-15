%% s13_theta_by_performance.m
% Step 13 (exploratory; Supplementary Note 1). Is the Experiment 2 delay
% effect carried by lapse trials (few or no items retained) or by unusually
% good trials? A lapse account predicts low theta on 0-1-item trials and
% little difference among the rest.
%   A  Mean within-participant z-scored theta (specparam, band mean) on
%      trials with 0-1, 2, 3 and 4+ items correct, each tested against zero.
%   B  Contrasts: 0-1 items minus the mean of the other bins (lapse account),
%      and 4+ minus 2 items.
%   C  Two-stage slope excluding 0-1-item trials.
%   Also the proportion of 0-1-item trials per participant.
%
% Output: output/results/theta_by_performance (.csv, .txt)

cfg = config();
EXP_NUM = 2;
PERFORMANCE_BINS = {[0 1], 2, 3, [4 5 6]};
BIN_LABELS = ["0-1 items", "2 items", "3 items", "4+ items"];
MIN_TRIALS_PER_BIN = 10;

trials = primary_trials(load_trials(cfg, EXP_NUM, 'published', 'delay'), EXP_NUM);
participants = unique(trials.participant);
bin_means = nan(numel(participants), numel(PERFORMANCE_BINS));
lapse_proportion = nan(numel(participants), 1);
for i = 1:numel(participants)
    own = trials(trials.participant == participants(i), :);
    theta_z = (own.theta_specparam - mean(own.theta_specparam)) / std(own.theta_specparam);
    for b = 1:numel(PERFORMANCE_BINS)
        in_bin = ismember(own.items_correct, PERFORMANCE_BINS{b});
        if nnz(in_bin) >= MIN_TRIALS_PER_BIN
            bin_means(i, b) = mean(theta_z(in_bin));
        end
    end
    lapse_proportion(i) = mean(own.items_correct <= 1);
end
fprintf('0-1-item trials: mean proportion %.2f (range %.2f-%.2f)\n', ...
        mean(lapse_proportion), min(lapse_proportion), max(lapse_proportion));

% A: theta in each performance bin
results = {};
for b = 1:numel(PERFORMANCE_BINS)
    results{end+1} = labelled(bin_means(:, b), EXP_NUM, "theta z: " + BIN_LABELS(b)); %#ok<SAGROW>
end

% B: contrasts, in participants with every bin
complete = all(~isnan(bin_means), 2);
lapse_minus_rest = bin_means(complete, 1) - mean(bin_means(complete, 2:end), 2);
best_minus_two = bin_means(complete, 4) - bin_means(complete, 2);
results{end+1} = labelled(lapse_minus_rest, EXP_NUM, "0-1 items minus 2-4+ items");
results{end+1} = labelled(best_minus_two, EXP_NUM, "4+ items minus 2 items");

% C: slope without lapse trials
without_lapses = trials(trials.items_correct >= 2, :);
slopes = two_stage(without_lapses, 'items_correct', 'theta_specparam', 'none', {}, ...
                   cfg.min_trials_per_participant);
results{end+1} = labelled(slopes.slope, EXP_NUM, "two-stage slope excluding 0-1-item trials");

write_results(vertcat(results{:}), cfg, 'theta_by_performance');


function result = labelled(values, exp_num, test)
% One-sample test of per-participant values against zero, labelled.
values = values(~isnan(values));
result = add_labels(summarize_effects(values), 'experiment', exp_num, 'test', test);
end
