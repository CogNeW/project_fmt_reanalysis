%% run_all.m
% Rebuilds every result from the released data, in order. Each step reads
% only the outputs of earlier steps (in output/), so any step can be rerun
% on its own once the ones before it have run. The workspace is cleared
% before each step so no step's variables can shadow a function used later.

clear variables; s01_build_trial_tables      % port codes -> one row per trial, items correct
clear variables; s02_compute_spectra         % Morlet frontal spectra, one per analysis window
clear variables; s03_aperiodic_correction    % specparam (fooof) per trial -> corrected theta
clear variables; s04_main_analysis           % two-stage (primary), binomial GLMM, good - poor
clear variables; s05_robustness              % specification table, paired correction, power
clear variables; s06_is_it_theta             % frequency profile, bands, aperiodic, peaks
clear variables; s07_prearray_theta          % pre-array theta; van Engen's baseline subtraction
clear variables; s08_fit_sensitivity         % band effects under other aperiodic fits (knee, 2-30 Hz)
clear variables; s10_reviewer_checks         % peak criteria, drift and side, knee estimates, short windows
clear variables; s11_fourier_check           % Exp 2 delay under Fourier spectra: Hann periodogram, Slepian, multitaper
clear variables; s12_time_weighting          % Exp 2 delay: Morlet with Hann^2 time weighting; time-resolved slope
clear variables; s13_theta_by_performance    % exploratory: Exp 2 delay theta by items correct (Supplementary Note 1)
clear variables; s09_figures                % Figures 1-4, Table 1, Figure S1, Table S1 (reads s03-s12, so runs last)
