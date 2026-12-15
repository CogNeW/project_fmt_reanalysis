# Frontal theta and working memory: a reanalysis of Adam et al. (2018)

Does frontal theta predict how many items people remember, trial by trial? Adam et al. (2018) reported that it does, before and during the delay. Van Engen et al. (2026) found no relationship after aperiodic (1/f) correction. This repository reanalyses both of Adam et al.'s experiments with van Engen et al.'s aperiodic correction settings, and tests which of their other analytic choices account for the null result.

It contains the code for the manuscript "Frontomedial Theta Predicts Human Trial-by-Trial Working Memory Performance After Aperiodic Correction."

## Requirements

- MATLAB with the Statistics and Machine Learning Toolbox (tested on R2024b).
- Python with fooof 1.1.1: `pip install fooof==1.1.1`.
- [fooof_mat](https://github.com/fooof-tools/fooof_mat), the official MATLAB interface. It calls the Python package, so the fits are identical to fooof in Python.
- The Adam et al. (2018) data, from [OSF](https://osf.io/8xuk3/). The data are not included here.

## Running it

1. Arrange the data as below. The folder names must match.

   ```
   Adam2018/
     Experiment 1/
       Raw EEG Files (.rdf)/
       Segmented EEG Files (.mat)/
       Behavior Files (.mat)/
     Experiment 2/
       (the same three folders)
   ```

2. Set the three paths at the top of `config.m`, or set these environment variables:

   | Variable        | Path                                                         |
   | --------------- | ------------------------------------------------------------ |
   | `ADAM2018_DIR`  | The `Adam2018` folder above                                  |
   | `FOOOF_PYTHON`  | The Python executable that has fooof installed               |
   | `FOOOF_MAT_DIR` | The inner `fooof_mat` folder, which holds the `.m` functions |

3. Run `run_all.m` in MATLAB. Everything is written to `output/`, which is created if needed.

A full run from raw data takes a few hours, mostly for the single-trial specparam fits. Fits and some spectra are saved in `output/` and reused on later runs. **After changing a spectral or specparam setting, delete `output/` first**, or the old fits will be reused.

## Pipeline

`run_all.m` runs the steps in order, except that step 9 (figures) runs last because it reads the results of the others. Any step can be rerun on its own once the steps it depends on have run.

| Step | Script | What it does | Output |
| --- | --- | --- | --- |
| 1 | `s01_build_trial_tables.m` | Reads the port codes in each `.rdf` file to get every trial's block, trial number, set size and items correct. Joins these to the segmented EEG trial slots and Adam et al.'s artifact flags. | `trial_table_e<N>.csv`, `trial_table_checks_e<N>.csv` |
| 2 | `s02_compute_spectra.m` | Computes Morlet power at F3, F4 and Fz: 30 log-spaced frequencies from 2 to 40 Hz, averaged within each analysis window (see below), averaged over channels, then log10. | `spectra_e<N>_<window>.mat` |
| 3 | `s03_aperiodic_correction.m` | Runs specparam (fooof) on every trial and window with van Engen et al.'s settings and subtracts the aperiodic line. The predictor is the mean residual over 4–7 Hz. | `measures_e<N>_<window>.mat`, `fooof_cache/` |
| 4 | `s04_main_analysis.m` | Primary two-stage test, binomial GLMM check, poor vs good bins, behavior, and the influence of single participants. | `results/main_*`, `behavior.csv`, `influence.*` |
| 5 | `s05_robustness.m` | Specification table, paired corrected vs uncorrected slopes, and power at van Engen et al.'s sample sizes. | `results/spec_table.*`, `paired_correction.*`, `power.*` |
| 6 | `s06_is_it_theta.m` | Frequency profile with cluster-based permutation tests, band specificity, aperiodic parameters, and participants with vs without a theta peak. | `results/frequency_*`, `is_it_theta.*`, `exploratory_bands.*`, `participant_peaks.csv` |
| 7 | `s07_prearray_theta.m` | Pre-array theta and whether the delay effect is separate from it. Van Engen et al.'s cue-baseline subtraction, why it weakens the delay effect, and their R² exclusion. Experiment × interval, and both experiments pooled. | `results/prearray_theta.*`, `experiment_by_interval.*`, `pooled_experiments.*`, `r2_exclusion_diagnostics.*`, `baseline_mechanism.*` |
| 8 | `s08_fit_sensitivity.m` | Theta, alpha and beta effects under other aperiodic fits (fixed 2–30 Hz, knee 2–40 Hz) and with no correction. | `results/fit_sensitivity.*` |
| 9 | `s09_figures.m` | All figures and tables (see below). | `figures/` |
| 10 | `s10_reviewer_checks.m` | More liberal theta-peak criteria, van Engen et al.'s theta-peak group versus the rest, time-on-task and cued-side covariates, R² exclusion detail, knee estimates, shortened windows. | `results/peak_criteria.*`, `drift_and_side.*`, `r2_exclusion_detail.*`, `combined_bin_counts.*`, `knee_estimates.*`, `short_windows.*` |
| 11 | `s11_fourier_check.m` | The delay analysis with Fourier spectra over the same window: a single Hann-tapered periodogram (van Engen et al.'s estimator), a single Slepian taper, and three Slepian tapers (multitaper). Primary test, paired slope reductions relative to Morlet (raw vs adjusted), baseline comparison, alpha controls, and theta-peak groups. | `fourier/`, `results/fourier_check.*`, `fourier_fit_quality.*`, `welch_theta_peaks.csv` |
| 12 | `s12_time_weighting.m` | Exp 2 delay: Morlet power averaged with Hann² weights instead of uniformly (the periodogram's time weighting without its variance), and the slope of raw theta in 50-ms bins. Needs step 11. | `time_weighting/`, `results/time_weighting.*`, `time_weighting_fit_quality.*`, `time_resolved_slope.csv` |
| 13 | `s13_theta_by_performance.m` | Exploratory, Exp 2 delay: theta by number of items correct, and the slope without 0–1-item trials. | `results/theta_by_performance.*` |

Outputs are in `output/`. In the `results/` rows, every file is in `output/results/`, and `.*` means a `.csv` and a readable `.txt` copy.

## Figures and tables

Step 9 writes these to `output/figures/`:

| Item | File | Shows | Uses steps |
| --- | --- | --- | --- |
| Figure 1 | `figure1` | Participants' theta slopes, retention and pre-array | 3 |
| Figure 2 | `figure2` | Slope t statistic at each frequency, with significant clusters | 6 |
| Figure 3 | `figure3` | Exp 2 retention slope under each spectral estimator | 4, 6, 11, 12 |
| Figure 4 | `figure4` | Slopes under van Engen et al.'s analytic choices | 6, 7, 10 |
| Table 1 | `table1_specificity` | Specificity and robustness of the theta effect | 6, 8, 10 |
| Figure S1 | `figureS1` | Exp 2 slope of raw theta across the delay | 12 |
| Table S1 | `tableS1_estimators` | Exp 2 retention results under each spectral estimator | 4, 6, 7, 10, 11, 12 |

Supplementary Note 1 reports step 13.

## Analysis windows

Defined in `cfg.windows`, in ms from memory-array onset. The cue appears at −1100.

| Window | ms | Source |
| --- | --- | --- |
| `delay` | 400 to 1500 | The retention interval of Adam et al. (2018) and van Engen et al. (2026). |
| `prearray` | −500 to −100 | Adam et al.'s pre-array window, as stated in their text. |
| `prearray_0ms` | −500 to 0 | The same window as given in their Figure 6 caption. |
| `cue_baseline` | −1100 to 0 | Van Engen et al.'s per-trial baseline. |
| `delay_short` | 400 to 1300 | Shortened delay, further from the probe (step 10). |
| `prearray_short` | −500 to −300 | Shortened pre-array, further from the array (step 10). |
| `delay_late` | 600 to 1500 | Delay starting after the array-offset evoked response (step 10). |

## Analysis decisions

- **Data:** Adam et al.'s released segmented epochs, with no CSD and no ERP subtraction.
- **Trials:** kept when Adam et al.'s artifact flag is 0, the number of response clicks equals the set size, and an items-correct port code is present.
- **Participants:** Adam et al.'s published sets, 29 of 31 in Exp 1 and 38 of 45 in Exp 2. `load_trials(cfg, exp_num, 'all')` uses every participant.
- **Primary test (two-stage):** for each participant, regress items correct on theta, z-scored within that participant. In Exp 1, use set sizes 3 and 6 only, with a set-size factor. Then run a one-sample t-test on the slopes.
- **Check:** binomial GLMM of items correct out of set size, with a random theta slope by participant.
- **Comparison with Adam et al.:** poor vs good bins. In Exp 1 these are median splits within set sizes 3 and 6. In Exp 2, poor is 0–2 correct and good is 4–6 correct.
- **Specparam settings (van Engen et al.):** peak widths 2–8 Hz, minimum peak height 0.1 (their theta value), no limit on the number of peaks, fixed aperiodic mode, fitted over 2–40 Hz on a 0.5 Hz grid.
- **Theta-peak groups:** in the figures and tables, "peak-present" and "peak-absent" follow the theta-peak list in van Engen et al.'s [public code](https://github.com/voytekresearch/WM_specparam), copied into `config.m`. One Exp 1 participant (28) is on their list but was excluded from their analyses for low trial counts, so this participant is in neither group. Steps 6, 10 and 11 also classify peaks automatically, as checks.

## Data notes

- **Naming:** trials are identified by `participant`, `condition` and `trial_slot`, all 1-based. Accuracy is `items_correct`.
- **Participant 24, Exp 1:** the OSF behavior file covers only blocks 1–2. Accuracy comes from port codes, which give 720 trials. Elsewhere, port-code accuracy matches the behavior files on every trial (`trial_table_checks_e1.csv`). This participant is in the published set. Step 4 repeats the primary test without them (`influence.csv`).
- **Participant 14, Exp 1:** has a second 23-trial recording (`14_DWR_Bilateralb.rdf`) that was never segmented, so only the first recording is used.

## Shared functions (`lib/`)

| Function | Purpose |
| --- | --- |
| `read_erpss_events`, `trials_from_events` | Port codes to trials |
| `list_participants`, `segmented_file`, `output_file` | Find participants and build file paths |
| `morlet_power` | Wavelet power spectra |
| `setup_fooof`, `fit_specparam`, `aperiodic_line` | Connect to Python, fit specparam, and compute the fitted aperiodic line |
| `envelope_aperiodic` | Lower-envelope 1/f fit, used only as a comparison |
| `band_mean`, `zscore_within` | Band averages; z-scores within each participant |
| `load_trials`, `primary_trials` | Analysis-ready trials with exclusions; the primary test's trials |
| `exclude_poor_fits`, `vanengen_groups` | Van Engen et al.'s R² exclusion and theta-peak groups |
| `two_stage`, `summarize_effects` | Within-participant slopes; one-sample t-test of them |
| `welch_comparison` | Welch t-test between two groups of participants |
| `binomial_glmm` | Binomial GLMM check |
| `good_minus_poor` | Binned comparison |
| `add_labels`, `write_results` | Label a results table; save it as .csv and .txt |

## References

- Adam, K. C. S., Robison, M. K., & Vogel, E. K. (2018). Contralateral delay activity tracks fluctuations in working memory performance. *Journal of Cognitive Neuroscience, 30*(9), 1229–1240. https://doi.org/10.1162/jocn_a_01233
- van Engen, Q., Chau, G., Smith, A., Adam, K., Donoghue, T., & Voytek, B. (2026). Dissociating contributions of theta and alpha oscillations from aperiodic neural activity in human visual working memory. *Journal of Neuroscience, 46*(7). https://doi.org/10.1523/JNEUROSCI.2340-24.2025
