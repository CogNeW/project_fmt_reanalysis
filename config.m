function cfg = config()
%CONFIG  Every path, analysis setting and participant set used by the pipeline.
%   cfg = config() is the first line of every script. To run on another
%   machine, edit the three paths in the first block, or set the matching
%   environment variables.

cfg.repo_dir   = fileparts(mfilename('fullpath'));
cfg.thesis_dir = fileparts(cfg.repo_dir);

% ---- Paths ------------------------------------------------------------------
% Adam et al. (2018) OSF release
cfg.data_dir      = env_or_default('ADAM2018_DIR', fullfile(cfg.thesis_dir, 'Adam2018'));
% A Python install with fooof 1.1.1
cfg.python_exe    = env_or_default('FOOOF_PYTHON', 'C:\Users\Brian Kim\anaconda3\python.exe');
% The official MATLAB interface to fooof
cfg.fooof_mat_dir = env_or_default('FOOOF_MAT_DIR', fullfile(cfg.thesis_dir, 'fooof_mat', 'fooof_mat'));
cfg.output_dir    = fullfile(cfg.repo_dir, 'output');
cfg.results_dir   = fullfile(cfg.output_dir, 'results');

% ---- Spectrum: Morlet, frontal channels, Adam / van Engen delay window ------
cfg.sampling_rate   = 250;                                 % Hz
cfg.frontal_channels = {'F3', 'F4', 'Fz'};                 % power averaged over these, then log10
cfg.freqs           = logspace(log10(2), log10(40), 30);   % wavelet centre frequencies (Hz)
cfg.wavelet_cycles  = linspace(3, 7, 30);                  % cycles per wavelet
% Analysis windows, ms relative to memory-array onset, inclusive. The cue
% appears at -1100 ms. Every window gets its own spectra (s02) and fits (s03).
cfg.windows.delay        = [400 1500];   % Adam et al. (2018) and van Engen et al. delay window
cfg.windows.prearray     = [-500 -100];  % Adam et al.'s pre-array window, as stated in their text
cfg.windows.prearray_0ms = [-500 0];     % the same window as given in their Figure 6 caption
cfg.windows.cue_baseline = [-1100 0];    % van Engen et al.'s baseline: the whole cue period
% Shortened windows (s10 only): further from array onset and the probe, so
% low-frequency wavelets pull in less event-related activity.
cfg.windows.delay_short    = [400 1300];
cfg.windows.prearray_short = [-500 -300];
% Later delay window (s10 only): starts after the array-offset evoked response.
cfg.windows.delay_late     = [600 1500];
cfg.theta_band      = [4 7];                               % Hz, inclusive
cfg.alpha_band      = [8 12];
cfg.beta_band       = [13 30];

% ---- Aperiodic correction: specparam (fooof), van Engen et al. settings ----
cfg.specparam.fit_range         = [2 40];      % Hz
cfg.specparam.fit_freqs         = 2:0.5:40;    % Morlet freqs are log-spaced; fooof needs even steps
cfg.specparam.peak_width_limits = [2 8];
cfg.specparam.max_n_peaks       = inf;
cfg.specparam.min_peak_height   = 0.1;         % van Engen: 0.1 for theta (0.2 was their alpha value)
cfg.specparam.peak_threshold    = 2.0;         % fooof default
cfg.specparam.aperiodic_mode    = 'fixed';

% ---- Statistics ---------------------------------------------------------------
cfg.min_trials_per_participant = 30;
% van Engen et al.'s fit-quality exclusion (s07 E and G, s10; not the primary analysis):
% drop trials whose specparam R^2 is more than this many SDs below the mean of
% their participant x condition. R^2 rises with theta, so this removes low-theta trials.
cfg.vanengen_r2_exclusion_sd = 2;
cfg.random_seed = 1;

% ---- Experiments --------------------------------------------------------------
% Port codes: memory array = condition code, block = 200 + b, trial = 100 + t,
% items correct = 80 + n, each response click = 10 + r.
cfg.exp(1).name            = 'Experiment 1';
cfg.exp(1).condition_codes = [31 33 36 41 43 46];   % order of eeg.conditionLabels
cfg.exp(1).set_sizes       = [ 1  3  6  1  3  6];
cfg.exp(1).sides           = [ 1  1  1  2  2  2];   % 1 = left, 2 = right
% First recording only: participant 14's 'b' restart was never segmented.
cfg.exp(1).rdf_name_pattern       = '^<participant>_DWR_BiL?ateral\.rdf$';
cfg.exp(1).behaviour_file_pattern = '<participant>_discreteWR_biLat.mat';
cfg.exp(1).published_participants = [1:14, 16, 17, 19:31];   % Adam et al. (2018): 29 of 31
% Participant 24's behaviour file covers blocks 1-2 only; accuracy comes from
% port codes. Results are also reported without them (s04 E).
cfg.exp(1).sensitivity_exclusions = 24;
% van Engen et al.'s (2026) theta-peak group, manually classified (their repo,
% WM_specparam/colourfulbirds/exp1_settings.py, SUB_THETA). Same participant numbering.
cfg.exp(1).vanengen_theta_participants = [1 5 7 10 11 16 17 18 19 22 23 28];
% Of these, rejected by their trial minimum (75 per set size; their t(9), n = 10).
% 18 is also outside our sample; 28 is in it and belongs to neither group (vanengen_groups).
cfg.exp(1).vanengen_rejected_low_trials = [18 28];

cfg.exp(2).name            = 'Experiment 2';
cfg.exp(2).condition_codes = [36 46];
cfg.exp(2).set_sizes       = [ 6  6];
cfg.exp(2).sides           = [ 1  2];
cfg.exp(2).rdf_name_pattern       = '^<participant>_DWR_bil?ateral_ss6.*\.rdf$';
cfg.exp(2).behaviour_file_pattern = '<participant>_discreteWR_biLat_ss6.mat';
cfg.exp(2).published_participants = [1 2 3 4 5 8 10 11 12 13 14 15 16 17 18 20 21 24 25 26 ...
                                     27 28 29 30 31 32 34 36 37 38 39 40 41 44 45 46 47 48];  % 38 of 45
cfg.exp(2).sensitivity_exclusions = [];
% van Engen et al.'s theta-peak group (WM_specparam/colourfulbirds/exp2_settings.py, SUB_THETA)
cfg.exp(2).vanengen_theta_participants = [1 2 3 4 8 9 10 11 12 27 30 31 34 38 39 40 41 42 47];
% Rejected by their trial minimum (40 per performance bin); neither is in our sample.
cfg.exp(2).vanengen_rejected_low_trials = [9 42];

for exp_num = 1:numel(cfg.exp)
    exp_dir = fullfile(cfg.data_dir, cfg.exp(exp_num).name);
    cfg.exp(exp_num).raw_dir       = fullfile(exp_dir, 'Raw EEG Files (.rdf)');
    cfg.exp(exp_num).segmented_dir = fullfile(exp_dir, 'Segmented EEG Files (.mat)');
    cfg.exp(exp_num).behaviour_dir = fullfile(exp_dir, 'Behavior Files (.mat)');
end

addpath(fullfile(cfg.repo_dir, 'lib'));
make_dir(cfg.output_dir);
make_dir(cfg.results_dir);
end


function value = env_or_default(name, default)
value = getenv(name);
if isempty(value)
    value = default;
end
end


function make_dir(path)
if ~isfolder(path)
    mkdir(path);
end
end
