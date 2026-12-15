%% s05_robustness.m
% Step 5. How much do the results depend on analysis choices, and on sample size?
%
%   A  Specification table. Correction (uncorrected / envelope / specparam /
%      specparam AUC) x participants (published / all) x outcome (items /
%      proportion correct) x set-size handling (Exp 1), two-stage; plus
%      good - poor for each correction and participant set.
%   B  Paired correction test. Within participant, is the corrected slope
%      larger than the uncorrected slope? (paired t-test of two-stage slopes,
%      primary specification)
%   C  Power at van Engen et al.'s sample sizes. Resample participants' own
%      effects with replacement at n = 10, 12, 17 and the full n; power is
%      the share of resamples with p < .05 in the observed direction.
%
% Output: output/results/spec_table, paired_correction, power (.csv and .txt)

cfg = config();
rng(cfg.random_seed);
write_results(specification_table(cfg), cfg, 'spec_table');

paired = {};
power = {};
for exp_num = 1:numel(cfg.exp)
    all_trials = load_trials(cfg, exp_num);
    [trials, set_size_term] = primary_trials(all_trials, exp_num);
    slopes_for = @(measure) two_stage(trials, 'items_correct', measure, set_size_term, {}, ...
                                      cfg.min_trials_per_participant);

    uncorrected = slopes_for('theta_uncorrected');
    for measure = ["theta_specparam", "theta_envelope"]
        paired{end+1} = paired_comparison(slopes_for(char(measure)), uncorrected, exp_num, measure); %#ok<SAGROW>
    end

    primary_effects = slopes_for('theta_specparam').slope;
    binned_effects = good_minus_poor(all_trials, 'theta_specparam', exp_num).difference;
    power{end+1} = resampled_power(primary_effects, +1, exp_num, "two-stage (primary)"); %#ok<SAGROW>
    power{end+1} = resampled_power(binned_effects, +1, exp_num, "good - poor (binned)"); %#ok<SAGROW>
end
write_results(vertcat(paired{:}), cfg, 'paired_correction');
write_results(vertcat(power{:}), cfg, 'power');


function results = specification_table(cfg)
MEASURES = ["theta_uncorrected", "theta_envelope", "theta_specparam", "theta_specparam_auc"];
% experiment, description, set sizes, set-size term
CELLS = {1, "all set sizes, no set-size term (confounded)", [1 3 6], 'none'
         1, "all set sizes, linear set size",               [1 3 6], 'linear'
         1, "all set sizes, set-size factor",               [1 3 6], 'factor'
         1, "set sizes 3+6, set-size factor (primary)",     [3 6],   'factor'
         1, "set size 6 only",                              6,       'none'
         2, "set size 6 (primary)",                         6,       'none'};
results = {};
for exp_num = 1:numel(cfg.exp)
    exp_cells = CELLS([CELLS{:, 1}] == exp_num, :);
    outcomes = ["items_correct", "proportion_correct"];
    if exp_num == 2
        outcomes = "items_correct";      % one set size, so proportion is items / 6
    end
    for participant_set = ["published", "all"]
        trials = load_trials(cfg, exp_num, char(participant_set));
        labels = {'experiment', exp_num, 'participants', participant_set};
        for measure = MEASURES
            for row = 1:size(exp_cells, 1)
                at_sizes = trials(ismember(trials.set_size, exp_cells{row, 3}), :);
                for outcome = outcomes
                    slopes = two_stage(at_sizes, char(outcome), char(measure), exp_cells{row, 4}, {}, ...
                                       cfg.min_trials_per_participant);
                    results{end+1} = summarize_effects(slopes.slope, labels{:}, 'measure', measure, ...
                        'specification', exp_cells{row, 2}, 'outcome', outcome); %#ok<AGROW>
                end
            end
            binned = good_minus_poor(trials, char(measure), exp_num);
            results{end+1} = summarize_effects(binned.difference, labels{:}, 'measure', measure, ...
                'specification', "good - poor (binned)", 'outcome', "items_correct"); %#ok<AGROW>
        end
    end
end
results = vertcat(results{:});
end


function result = paired_comparison(corrected, uncorrected, exp_num, measure)
both = innerjoin(corrected, uncorrected, 'Keys', 'participant');
increase = both.slope_corrected - both.slope_uncorrected;
result = summarize_effects(increase, 'experiment', exp_num, 'correction', measure);
result.mean_slope_uncorrected = mean(both.slope_uncorrected);
result.mean_slope_corrected = mean(both.slope_corrected);
result.share_increased = mean(increase > 0);
result.slope_correlation = corr(both.slope_corrected, both.slope_uncorrected);
end


function result = resampled_power(effects, expected_sign, exp_num, test)
SAMPLE_SIZES = [10 12 17];
N_RESAMPLES = 10000;
result = table(exp_num, test, numel(effects), mean(effects) / std(effects), ...
               'VariableNames', {'experiment', 'test', 'full_n', 'dz'});
for n = [SAMPLE_SIZES numel(effects)]
    resamples = effects(randi(numel(effects), N_RESAMPLES, n));
    t = mean(resamples, 2) ./ (std(resamples, 0, 2) / sqrt(n));
    p = 2 * tcdf(-abs(t), n - 1);
    if n == numel(effects)
        column = 'power_full_n';
    else
        column = sprintf('power_n%d', n);
    end
    result.(column) = mean(p < .05 & sign(t) == expected_sign);
end
end
