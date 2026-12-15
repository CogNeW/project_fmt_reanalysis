function slopes = two_stage(trials, outcome, predictor, set_size_term, covariates, min_trials)
%TWO_STAGE  Stage 1 of the two-stage test: one within-person slope per participant.
%   slopes = two_stage(trials, outcome, predictor, set_size_term, covariates, min_trials)
%
%   For each participant, regress the outcome on the predictor by ordinary
%   least squares. The predictor (and any covariates) are z-scored within that
%   participant, so the slope is in outcome units per within-person SD.
%   Stage 2 is a one-sample t-test of the slopes against zero (summarize_effects).
%
%   outcome, predictor : column names in trials
%   set_size_term      : 'none', 'linear' (z-scored set size) or 'factor' (dummy codes)
%   covariates         : cell array of column names to partial out (default {})
%   min_trials         : participants with fewer usable trials are skipped (default 30)
%   slopes             : table with participant, slope, n_trials
if nargin < 4, set_size_term = 'none'; end
if nargin < 5, covariates = {}; end
if nargin < 6, min_trials = 30; end

regressors = [{predictor}, covariates(:)'];
participants = unique(trials.participant);
slope = nan(numel(participants), 1);
n_trials = zeros(numel(participants), 1);

for i = 1:numel(participants)
    own = trials(trials.participant == participants(i), :);
    is_complete = ~isnan(own.(outcome));
    for name = regressors
        is_complete = is_complete & ~isnan(own.(name{1}));
    end
    own = own(is_complete, :);
    if height(own) < min_trials || numel(unique(own.(predictor))) < 2
        continue
    end

    design = ones(height(own), 1);
    for name = regressors
        design = [design, zscore(own.(name{1}))]; %#ok<AGROW>
    end
    set_sizes = unique(own.set_size);
    switch set_size_term
        case 'none'
        case 'linear'
            if numel(set_sizes) > 1
                design = [design, zscore(own.set_size)]; %#ok<AGROW>
            end
        case 'factor'
            for size_level = set_sizes(2:end)'
                design = [design, double(own.set_size == size_level)]; %#ok<AGROW>
            end
        otherwise
            error('two_stage:setSizeTerm', 'Unknown set_size_term ''%s''.', set_size_term);
    end

    coefficients = design \ own.(outcome);
    slope(i) = coefficients(2);
    n_trials(i) = height(own);
end

has_slope = ~isnan(slope);
slopes = table(participants(has_slope), slope(has_slope), n_trials(has_slope), ...
               'VariableNames', {'participant', 'slope', 'n_trials'});
end
