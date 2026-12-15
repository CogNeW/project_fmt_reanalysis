function row = welch_comparison(group1, group2, label)
%WELCH_COMPARISON  Welch t test between two independent groups of per-participant effects.
%   row = welch_comparison(group1, group2, label)
%   One row in summarize_effects columns, for group1 - group2, after the label
%   column 'comparison'. The dz column holds Cohen's d (groups are independent).
[~, p, ci, stats] = ttest2(group1, group2, 'Vartype', 'unequal');
mean_difference = mean(group1) - mean(group2);
welch_se = sqrt(var(group1) / numel(group1) + var(group2) / numel(group2));
cohens_d = mean_difference / sqrt((var(group1) + var(group2)) / 2);
row = table(label, mean_difference, welch_se, ci(1), ci(2), stats.tstat, stats.df, p, cohens_d, ...
    numel(group1) + numel(group2), 'VariableNames', ...
    {'comparison', 'mean', 'se', 'ci_low', 'ci_high', 't', 'df', 'p', 'dz', 'n'});
end
