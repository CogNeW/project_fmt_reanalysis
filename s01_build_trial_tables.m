%% s01_build_trial_tables.m
% Step 1. One row per trial, with items correct read from the port codes.
%
% Why port codes: the released segmented EEG files carry no trial index, and
% EEG and behaviour trial counts never match exactly. In the raw .rdf event
% stream, every memory-array onset is followed by its block, trial and
% items-correct codes, so each EEG trial can be labelled directly. The
% behaviour files are read only as a cross-check. (Participant 24's Exp 1
% behaviour file covers blocks 1-2 only, so their accuracy comes from the
% port codes alone; see README.)
%
% Output, per experiment:
%   output/trial_table_e<N>.csv, one row per memory-array onset
%     participant, condition, trial_slot   which EEG trial this is (1-based;
%                                          condition in eeg.conditionLabels order)
%     set_size, side, block, trial
%     items_correct                        from the port code; -1 if absent
%     n_clicks, clicks_match_set_size
%     rt_first_click_ms, rt_last_click_ms
%     artifact_flag                        Adam et al.'s flag; -1 = no EEG for this trial
%     behaviour_items_correct              from the behaviour file; NaN if unmatched
%   output/trial_table_checks_e<N>.csv, one row per participant

cfg = config();
for exp_num = 1:numel(cfg.exp)
    exp_cfg = cfg.exp(exp_num);
    participants = list_participants(exp_cfg);
    trial_tables = cell(numel(participants), 1);
    checks = cell(numel(participants), 1);

    for i = 1:numel(participants)
        participant = participants(i);
        trials = trials_from_events(read_erpss_events(rdf_file(exp_cfg, participant)), exp_cfg);
        trials = addvars(trials, repmat(participant, height(trials), 1), ...
                         'Before', 1, 'NewVariableNames', 'participant');

        trials.artifact_flag = artifact_flags(segmented_file(exp_cfg, participant), trials);
        trials.clicks_match_set_size = trials.n_clicks == trials.set_size;
        trials.rt_first_click_ms = samples_to_ms(trials.first_click_sample - trials.array_sample, cfg);
        trials.rt_last_click_ms  = samples_to_ms(trials.last_click_sample - trials.array_sample, cfg);
        trials.rt_first_click_ms(trials.first_click_sample < 0) = NaN;
        trials.rt_last_click_ms(trials.last_click_sample < 0) = NaN;
        trials.behaviour_items_correct = behaviour_items_correct(exp_cfg, participant, trials);
        trials = removevars(trials, {'array_sample', 'first_click_sample', 'last_click_sample'});
        trial_tables{i} = trials;

        checks{i} = participant_checks(participant, trials);
        fprintf('Exp %d participant %2d: %4d trials, %4d clean, %4d matched to behaviour (agree %.3f)\n', ...
            exp_num, participant, height(trials), checks{i}.n_clean, ...
            checks{i}.n_behaviour_matched, checks{i}.behaviour_agreement);
    end

    writetable(vertcat(trial_tables{:}), output_file(cfg, 'trial_table', exp_num));
    writetable(vertcat(checks{:}), fullfile(cfg.output_dir, sprintf('trial_table_checks_e%d.csv', exp_num)));
end


function path = rdf_file(exp_cfg, participant)
% The participant's first recording (names sorted, so '' comes before 'b').
files = dir(fullfile(exp_cfg.raw_dir, '*.rdf'));
names = sort({files.name});
pattern = strrep(exp_cfg.rdf_name_pattern, '<participant>', num2str(participant));
matches = names(~cellfun(@isempty, regexpi(names, pattern, 'once')));
assert(~isempty(matches), 'No .rdf file for participant %d', participant);
path = fullfile(exp_cfg.raw_dir, matches{1});
end


function flags = artifact_flags(seg_path, trials)
% Adam et al.'s artifact flag for each trial; -1 where the trial has no EEG.
artifact_index = h5read(seg_path, '/eeg/arf/artifactInd');                       % condition x slot
first_sample = h5read(seg_path, '/eeg/data', [1 1 1 1], [Inf Inf 1 1]);          % condition x slot
has_eeg = ~isnan(first_sample);

flags = -ones(height(trials), 1);
in_file = trials.trial_slot <= size(artifact_index, 2);
index = sub2ind(size(artifact_index), trials.condition(in_file), trials.trial_slot(in_file));
file_flags = double(artifact_index(index));
file_flags(~has_eeg(index)) = -1;
flags(in_file) = file_flags;
end


function ms = samples_to_ms(n_samples, cfg)
ms = n_samples / cfg.sampling_rate * 1000;
end


function items = behaviour_items_correct(exp_cfg, participant, trials)
% Items correct from the behaviour file, matched on block and trial; NaN if unmatched.
items = nan(height(trials), 1);
path = fullfile(exp_cfg.behaviour_dir, strrep(exp_cfg.behaviour_file_pattern, '<participant>', num2str(participant)));
if ~isfile(path)
    return
end
behaviour = load(path, 'data');
behaviour = behaviour.data;
[n_trials_per_block, n_blocks] = size(behaviour.setSize);
in_file = trials.block >= 1 & trials.block <= n_blocks & trials.trial >= 1 & trials.trial <= n_trials_per_block;
index = sub2ind([n_trials_per_block n_blocks], trials.trial(in_file), trials.block(in_file));
matched = behaviour.trialAcc(index);
matched(isnan(behaviour.setSize(index))) = NaN;      % trial not run
items(in_file) = matched;
end


function check = participant_checks(participant, trials)
both_known = ~isnan(trials.behaviour_items_correct) & trials.items_correct >= 0;
check = table(participant, height(trials), nnz(trials.artifact_flag >= 0), ...
    nnz(trials.artifact_flag == 0), nnz(~isnan(trials.behaviour_items_correct)), ...
    mean(trials.behaviour_items_correct(both_known) == trials.items_correct(both_known)), ...
    nnz(trials.items_correct < 0), nnz(~trials.clicks_match_set_size), ...
    'VariableNames', {'participant', 'n_arrays', 'n_with_eeg', 'n_clean', 'n_behaviour_matched', ...
                      'behaviour_agreement', 'n_missing_accuracy_code', 'n_click_count_mismatch'});
end
