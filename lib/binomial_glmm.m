function result = binomial_glmm(trials, exp_num, predictor, covariates)
%BINOMIAL_GLMM  Predictor coefficient from a binomial GLMM of items correct out of set size.
%   result = binomial_glmm(trials, exp_num, predictor, covariates)
%   items_correct out of set_size ~ z(predictor) [+ z(covariates)] [+ set-size
%   factor in Exp 1] + (1 + z(predictor) | participant). The predictor and
%   covariates are z-scored within participant. Returns a one-row table in the
%   same format as summarize_effects (estimate in log-odds per within-person SD).
if nargin < 4, covariates = {}; end

columns = [{predictor}, covariates(:)'];
is_complete = true(height(trials), 1);
for name = columns
    is_complete = is_complete & ~isnan(trials.(name{1}));
end
trials = trials(is_complete, :);

terms = cell(1, numel(columns));
for k = 1:numel(columns)
    terms{k} = sprintf('z%d', k);
    trials.(terms{k}) = zscore_within(trials.(columns{k}), trials.participant);
end
trials.participant = categorical(trials.participant);
trials.set_size_factor = categorical(trials.set_size);

fixed = strjoin(terms, ' + ');
if exp_num == 1
    fixed = [fixed ' + set_size_factor'];
end
formula = sprintf('items_correct ~ %s + (1 + z1 | participant)', fixed);
model = fitglme(trials, formula, 'Distribution', 'binomial', 'BinomialSize', trials.set_size);

coefficient = model.Coefficients(strcmp(model.Coefficients.Name, 'z1'), :);
result = table(coefficient.Estimate, coefficient.SE, coefficient.Lower, coefficient.Upper, ...
               coefficient.tStat, coefficient.DF, coefficient.pValue, NaN, ...
               numel(categories(trials.participant)), ...
               'VariableNames', {'mean', 'se', 'ci_low', 'ci_high', 't', 'df', 'p', 'dz', 'n'});
end
