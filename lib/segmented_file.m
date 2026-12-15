function path = segmented_file(exp_cfg, participant)
%SEGMENTED_FILE  Path to one participant's segmented EEG file.
path = fullfile(exp_cfg.segmented_dir, sprintf('%d_EEG_timeLockMem.mat', participant));
end
