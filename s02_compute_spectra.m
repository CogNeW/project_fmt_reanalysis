%% s02_compute_spectra.m
% Step 2. Frontal power spectrum of every EEG trial, in each analysis window.
%
% Data: Adam et al.'s released segmented epochs (no CSD, no ERP subtraction).
% At each of F3, F4 and Fz: Morlet power at 30 log-spaced frequencies
% (2-40 Hz, 3-7 cycles), averaged over each window in cfg.windows (delay,
% pre-array, van Engen's cue baseline; see config.m). Power is then averaged
% over the three channels and log10-transformed. The whole padded epoch
% (from -1900 or -2000 ms) is convolved, so every window has wavelet room.
%
% Output, per experiment and window: output/spectra_e<N>_<window>.mat
%   trial_keys : table of participant, condition, trial_slot (every EEG trial,
%                before exclusions), one row per spectrum
%   log_power  : trials x 30, log10 power
%   freqs      : 1 x 30, Hz
%   window_ms  : [start end]

cfg = config();
window_names = fieldnames(cfg.windows);
for exp_num = 1:numel(cfg.exp)
    exp_cfg = cfg.exp(exp_num);
    participants = list_participants(exp_cfg);
    keys_per_participant = cell(numel(participants), 1);
    power_per_participant = cell(numel(participants), 1);

    for i = 1:numel(participants)
        participant = participants(i);
        loaded = load(segmented_file(exp_cfg, participant), 'eeg');
        eeg = loaded.eeg;                                    % eeg.data: condition x slot x channel x time
        [~, channel_index] = ismember(cfg.frontal_channels, eeg.chanLabels);
        in_windows = false(numel(eeg.time_long), numel(window_names));
        for w = 1:numel(window_names)
            limits = cfg.windows.(window_names{w});
            in_windows(:, w) = eeg.time_long >= limits(1) & eeg.time_long <= limits(2);
        end

        has_eeg = ~isnan(eeg.data(:, :, 1, 1));              % condition x slot
        [condition, trial_slot] = find(has_eeg);
        frontal = permute(eeg.data(:, :, channel_index, :), [4 1 2 3]);       % time x condition x slot x channel
        frontal = reshape(frontal, size(frontal, 1), [], numel(channel_index)); % time x trial x channel
        frontal = frontal(:, has_eeg(:), :);

        power = 0;                                           % freqs x trials x windows
        for ch = 1:numel(channel_index)
            power = power + morlet_power(frontal(:, :, ch), cfg.freqs, cfg.wavelet_cycles, ...
                                         cfg.sampling_rate, in_windows);
        end
        power = power / numel(channel_index);

        keys_per_participant{i} = table(repmat(participant, numel(condition), 1), condition, trial_slot, ...
                                        'VariableNames', {'participant', 'condition', 'trial_slot'});
        power_per_participant{i} = log10(permute(power, [2 1 3]));          % trials x freqs x windows
        fprintf('Exp %d participant %2d: %d trials\n', exp_num, participant, numel(condition));
    end

    trial_keys = vertcat(keys_per_participant{:});
    all_log_power = vertcat(power_per_participant{:});
    freqs = cfg.freqs;
    for w = 1:numel(window_names)
        log_power = all_log_power(:, :, w);
        window_ms = cfg.windows.(window_names{w});
        save(output_file(cfg, 'spectra', exp_num, window_names{w}), ...
             'trial_keys', 'log_power', 'freqs', 'window_ms');
    end
end
