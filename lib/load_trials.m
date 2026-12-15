function trials = load_trials(cfg, exp_num, participant_set, window)
%LOAD_TRIALS  Analysis-ready trials: the s01 trial table joined to one window's s03 measures.
%   trials = load_trials(cfg, exp_num)                         published participants, delay window
%   trials = load_trials(cfg, exp_num, 'all')                  every participant
%   trials = load_trials(cfg, exp_num, 'published', 'prearray') another window from cfg.windows
%
%   Keeps trials that Adam et al. did not flag as artifacts, with one click
%   per item and an items-correct port code. Adds proportion_correct.
if nargin < 3, participant_set = 'published'; end
if nargin < 4, window = 'delay'; end

trial_table = readtable(output_file(cfg, 'trial_table', exp_num));
measures = load(output_file(cfg, 'measures', exp_num, window), 'trial_measures');
trials = innerjoin(trial_table, measures.trial_measures, ...
                   'Keys', {'participant', 'condition', 'trial_slot'});

is_usable = trials.artifact_flag == 0 & trials.clicks_match_set_size & trials.items_correct >= 0;
trials = trials(is_usable, :);

switch participant_set
    case 'published'
        trials = trials(ismember(trials.participant, cfg.exp(exp_num).published_participants), :);
    case 'all'
    otherwise
        error('load_trials:participantSet', 'participant_set must be ''published'' or ''all''.');
end
trials.proportion_correct = trials.items_correct ./ trials.set_size;
end

