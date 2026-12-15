function trials = trials_from_events(events, exp_cfg)
%TRIALS_FROM_EVENTS  One row per memory-array onset, labelled from the port codes.
%   trials = trials_from_events(events, exp_cfg)
%   events  : from read_erpss_events
%   exp_cfg : cfg.exp(exp_num) from config.m
%
%   Port of Ed Vogel's build_trial_table.py. The segmented EEG files keep the
%   trials of each condition in recording order, so the k-th memory array of
%   condition c in the event stream is EEG trial slot k of condition c.
%
%   Columns: condition, trial_slot, set_size, side, block, trial,
%   items_correct, n_clicks, array_sample, first_click_sample,
%   last_click_sample. Codes that are missing are -1.

MISSING = -1;
codes = events.code;
samples = events.sample;
array_rows = find(ismember(codes, exp_cfg.condition_codes));
n_trials = numel(array_rows);

condition = zeros(n_trials, 1);
n_clicks = zeros(n_trials, 1);
[block, trial, items_correct, first_click_sample, last_click_sample] = deal(MISSING * ones(n_trials, 1));

for k = 1:n_trials
    onset_row = array_rows(k);
    condition(k) = find(exp_cfg.condition_codes == codes(onset_row));

    % Block and trial: the most recent block / trial code before this array.
    earlier_codes = codes(1:onset_row - 1);
    block_row = find(earlier_codes >= 201 & earlier_codes <= 260, 1, 'last');
    trial_row = find(earlier_codes >= 101 & earlier_codes <= 130, 1, 'last');
    if ~isempty(block_row)
        block(k) = earlier_codes(block_row) - 200;
    end
    if ~isempty(trial_row)
        trial(k) = earlier_codes(trial_row) - 100;
    end

    % Responses: everything between this array and the next one.
    if k < n_trials
        last_row = array_rows(k + 1) - 1;
    else
        last_row = numel(codes);
    end
    trial_codes = codes(onset_row + 1:last_row);
    trial_samples = samples(onset_row + 1:last_row);
    accuracy_codes = trial_codes(trial_codes >= 80 & trial_codes <= 86);
    click_samples = trial_samples(trial_codes >= 11 & trial_codes <= 16);

    if ~isempty(accuracy_codes)
        items_correct(k) = accuracy_codes(1) - 80;
    end
    n_clicks(k) = numel(click_samples);
    if ~isempty(click_samples)
        first_click_sample(k) = click_samples(1);
        last_click_sample(k) = click_samples(end);
    end
end

% EEG trial slot = order of this array among arrays of the same condition.
trial_slot = zeros(n_trials, 1);
for c = 1:numel(exp_cfg.condition_codes)
    is_condition = condition == c;
    trial_slot(is_condition) = 1:nnz(is_condition);
end

trials = table(condition, trial_slot);
trials.set_size = exp_cfg.set_sizes(condition)';
trials.side = exp_cfg.sides(condition)';
trials.block = block;
trials.trial = trial;
trials.items_correct = items_correct;
trials.n_clicks = n_clicks;
trials.array_sample = samples(array_rows);
trials.first_click_sample = first_click_sample;
trials.last_click_sample = last_click_sample;
end
