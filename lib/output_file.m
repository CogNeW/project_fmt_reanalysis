function path = output_file(cfg, kind, exp_num, window)
%OUTPUT_FILE  Path of a pipeline output.
%   output_file(cfg, 'trial_table', exp_num)         trial_table_e<N>.csv   (s01)
%   output_file(cfg, 'spectra', exp_num, window)      spectra_e<N>_<window>.mat  (s02)
%   output_file(cfg, 'measures', exp_num, window)     measures_e<N>_<window>.mat (s03)
%   window is a field name of cfg.windows, e.g. 'delay'.
switch kind
    case 'trial_table'
        name = sprintf('trial_table_e%d.csv', exp_num);
    case {'spectra', 'measures'}
        assert(isfield(cfg.windows, window), 'Unknown window ''%s''.', window);
        name = sprintf('%s_e%d_%s.mat', kind, exp_num, window);
    otherwise
        error('output_file:kind', 'Unknown output kind ''%s''.', kind);
end
path = fullfile(cfg.output_dir, name);
end
