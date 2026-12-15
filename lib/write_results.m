function write_results(results, cfg, name)
%WRITE_RESULTS  Save a results table as <name>.csv and a readable <name>.txt, and print it.
writetable(results, fullfile(cfg.results_dir, [name '.csv']));
text = char(formattedDisplayText(results, 'SuppressMarkup', true));
file_id = fopen(fullfile(cfg.results_dir, [name '.txt']), 'w');
fprintf(file_id, '%s', text);
fclose(file_id);
fprintf('\n%s\n%s', name, text);
end
