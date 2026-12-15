function participants = list_participants(exp_cfg)
%LIST_PARTICIPANTS  Participant numbers that have a segmented EEG file, ascending.
files = dir(fullfile(exp_cfg.segmented_dir, '*_EEG_timeLockMem.mat'));
participants = sort(cellfun(@(name) str2double(strtok(name, '_')), {files.name}));
end
