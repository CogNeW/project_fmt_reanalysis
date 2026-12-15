function result = summarize_effects(effects, varargin)
%SUMMARIZE_EFFECTS  Stage 2: one-sample t-test of per-participant effects against zero.
%   result = summarize_effects(effects, 'label_name', label_value, ...)
%   Returns a one-row table: the labels, then mean, se, ci_low, ci_high,
%   t, df, p, dz (mean / SD) and n.
effects = effects(~isnan(effects));
n = numel(effects);
[~, p, ci, stats] = ttest(effects);
result = table(mean(effects), std(effects) / sqrt(n), ci(1), ci(2), stats.tstat, stats.df, p, ...
               mean(effects) / std(effects), n, ...
               'VariableNames', {'mean', 'se', 'ci_low', 'ci_high', 't', 'df', 'p', 'dz', 'n'});
result = add_labels(result, varargin{:});
end
