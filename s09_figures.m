%% s09_figures.m
% Step 9. Paper figures and tables, from the outputs of steps 3-8 and 10-12.
%
%   Figure 1  Participant slopes (items correct per within-person SD of
%             aperiodic-adjusted theta), retention and pre-array, each
%             participant's two slopes joined; group mean and 95% CI.
%   Figure 2  Frequency profiles: two-stage t at each frequency for
%             aperiodic-adjusted and raw power, experiment x interval, with
%             cluster-corrected clusters (p < .05) marked.
%   Figure 3  Exp 2 retention slope of raw and aperiodic-adjusted theta under
%             each spectral estimator (s11, s12), with 95% CIs.
%   Figure 4  Retention slope under van Engen et al.'s analytic choices.
%             Every predictor is z-scored within participant, so all slopes
%             are items per SD and share one axis.
%   Table 1   Specificity and robustness of the theta effect, for all four
%             experiment x interval combinations: b and p in each cell.
%
% "Peak-present" / "peak-absent" participants are those inside / outside van
% Engen et al.'s own theta-peak list (lib/vanengen_groups).
%
% Output: output/figures/figure<N>.pdf and .png, table1_specificity.csv

cfg = config();
figure_dir = fullfile(cfg.output_dir, 'figures');
if ~isfolder(figure_dir)
    mkdir(figure_dir);
end
style = figure_style();
rng(cfg.random_seed);    % jitter in Figure 1

save_figure(figure1_slopes(cfg, style), figure_dir, 'figure1');
save_figure(figure2_profiles(cfg, style), figure_dir, 'figure2');
save_figure(figure3_estimators(cfg, style), figure_dir, 'figure3');
save_figure(figure4_vanengen(cfg, style), figure_dir, 'figure4');
table1 = table1_specificity(cfg);
writetable(table1, fullfile(figure_dir, 'table1_specificity.csv'));
write_markdown_table(table1, fullfile(figure_dir, 'table1_specificity.md'));
% Supplementary: spectral estimator (s11, s12) and time-resolved slope (s12)
save_figure(figureS1_time_resolved(cfg, style), figure_dir, 'figureS1');
tableS1 = tableS1_estimators(cfg);
writetable(tableS1, fullfile(figure_dir, 'tableS1_estimators.csv'));
write_markdown_table(tableS1, fullfile(figure_dir, 'tableS1_estimators.md'));


function style = figure_style()
% Colours from the validated categorical palette (blue, orange); chrome in neutral inks.
style.series = [hex2rgb('#2a78d6'); hex2rgb('#eb6834')];   % Exp 1, Exp 2 / adjusted, raw
style.ink = hex2rgb('#0b0b0b');
style.secondary_ink = hex2rgb('#52514e');
style.muted = hex2rgb('#898781');
style.gridline = hex2rgb('#e1e0d9');
style.baseline = hex2rgb('#c3c2b7');
style.band_fill = hex2rgb('#f1f0ec');
style.band_fill_light = hex2rgb('#f7f6f3');   % alpha and beta, lighter than theta
style.summary = style.series * 0.72;     % darker shade of each hue, for means and CIs
style.font = 'Arial';
style.font_size = 9;
end


function fig = figure1_slopes(cfg, style)
INTERVALS = ["delay", "prearray"];
INTERVAL_LABELS = ["Retention", "Pre-array"];
fig = new_figure(style, 7, 3.2);
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for exp_num = 1:2
    ax = nexttile(layout);
    style_axes(ax, style);
    slopes = nan(0, 2);
    for i = 1:2
        [trials, set_size_term] = primary_trials(load_trials(cfg, exp_num, 'published', char(INTERVALS(i))), exp_num);
        result = two_stage(trials, 'items_correct', 'theta_specparam', set_size_term, {}, cfg.min_trials_per_participant);
        slopes(1:height(result), i) = result.slope;
    end
    jitter = (rand(size(slopes, 1), 1) - 0.5) * 0.18;
    yline(ax, 0, 'Color', style.baseline, 'LineWidth', 1);
    for p = 1:size(slopes, 1)
        plot(ax, [1 2] + jitter(p), slopes(p, :), '-', 'Color', [style.muted 0.35], 'LineWidth', 0.5);
    end
    for i = 1:2
        scatter(ax, i + jitter, slopes(:, i), 16, style.series(exp_num, :), 'filled', ...
            'MarkerFaceAlpha', 0.55, 'MarkerEdgeColor', 'w', 'LineWidth', 0.5);
        summary = summarize_effects(slopes(:, i));
        errorbar(ax, i + 0.28, summary.mean, summary.mean - summary.ci_low, summary.ci_high - summary.mean, ...
            'o', 'Color', style.summary(exp_num, :), ...
            'MarkerFaceColor', marker_fill(summary.p, style.summary(exp_num, :)), 'MarkerSize', 5, ...
            'LineWidth', 1.2, 'CapSize', 5);
        text(ax, i, 0.235, p_label(summary.p), 'Color', style.secondary_ink, ...
            'FontName', style.font, 'FontSize', style.font_size, 'HorizontalAlignment', 'center');
    end
    set(ax, 'XTick', [1 2], 'XTickLabel', INTERVAL_LABELS, 'XLim', [0.5 2.6], 'YLim', [-0.3 0.26]);
    if exp_num == 1
        ylabel(ax, {'Slope (items correct per SD of', 'aperiodic-adjusted theta)'});
    end
    title(ax, sprintf('Experiment %d (n = %d)', exp_num, size(slopes, 1)), 'FontWeight', 'normal', ...
          'Color', style.ink, 'FontSize', style.font_size * 1.5);
end
linkaxes(layout.Children, 'y');
end


function fig = figure2_profiles(cfg, style)
% Rows = intervals, columns = experiments, so each retention panel sits next to
% the other retention panel. Theta, alpha and beta are shaded and labelled;
% each significant positive cluster is marked at its peak frequency.
profiles = readtable(fullfile(cfg.results_dir, 'frequency_profile.csv'), 'TextType', 'string');
clusters = readtable(fullfile(cfg.results_dir, 'frequency_clusters.csv'), 'TextType', 'string');
MEASURES = ["t_corrected", "t_uncorrected"];
CLUSTER_MEASURES = ["corrected", "uncorrected"];
LINE_STYLES = ["-", "--"];
WINDOWS = ["delay", "prearray"];
WINDOW_LABELS = ["retention", "pre-array"];
BANDS = struct('name', {'Theta', 'Alpha', 'Beta'}, 'range', {cfg.theta_band, cfg.alpha_band, cfg.beta_band}, ...
               'fill', {style.band_fill, style.band_fill_light, style.band_fill_light});
Y_LIMITS = [-5.8 7.6];          % room above the curves (|t| <= 4.4) for cluster bars and band labels
POSITIVE_BAR_Y = [5.6 5.1];     % adjusted, raw
NEGATIVE_BAR_Y = [-5.4 -4.9];
BAND_LABEL_Y = 7.15;
fig = new_figure(style, 7, 5.4);
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
handles = gobjects(1, 2);
for w = 1:2
    for exp_num = 1:2
        ax = nexttile(layout);
        style_axes(ax, style);
        % No horizontal gridlines: the +/-2 lines would hide the t threshold (about 2.03).
        set(ax, 'XScale', 'log', 'XLim', [2 40], 'YLim', Y_LIMITS, 'YTick', -4:2:4, 'YGrid', 'off', ...
            'XTick', [2 4 7 12 20 30 40], 'XMinorTick', 'off');
        for band = BANDS
            patch(ax, band.range([1 2 2 1]), Y_LIMITS([1 1 2 2]), band.fill, 'EdgeColor', 'none');
            text(ax, geomean(band.range), BAND_LABEL_Y, band.name, 'Color', style.secondary_ink, ...
                 'FontName', style.font, 'FontSize', style.font_size - 1, 'HorizontalAlignment', 'center');
        end
        own = profiles(profiles.experiment == exp_num & profiles.window == WINDOWS(w), :);
        threshold = tinv(0.975, numel(unique_participants(cfg, exp_num)) - 1);
        yline(ax, 0, 'Color', style.baseline, 'LineWidth', 1);
        yline(ax, [-threshold threshold], ':', 'Color', style.ink, 'LineWidth', 1.6);
        for m = 1:2
            handles(m) = plot(ax, own.freq, own.(MEASURES(m)), LINE_STYLES(m), ...
                'Color', style.series(m, :), 'LineWidth', 2);
            significant = clusters(clusters.experiment == exp_num & clusters.window == WINDOWS(w) ...
                & clusters.measure == CLUSTER_MEASURES(m) & clusters.p < 0.05, :);
            for c = 1:height(significant)
                range = [significant.freq_low(c) significant.freq_high(c)];
                if significant.direction(c) == "positive"
                    bar_y = POSITIVE_BAR_Y(m);
                else
                    bar_y = NEGATIVE_BAR_Y(m);
                end
                plot(ax, range, [bar_y bar_y], '-', 'Color', style.series(m, :), 'LineWidth', 3.5);
                if significant.direction(c) == "positive"
                    mark_cluster_peak(ax, own, MEASURES(m), range, bar_y, m, style);
                end
            end
        end
        title(ax, sprintf('Experiment %d, %s', exp_num, WINDOW_LABELS(w)), 'FontWeight', 'normal', ...
              'Color', style.ink, 'FontSize', style.font_size * 1.3);
        if w == 2
            xlabel(ax, 'Frequency (Hz)');
        end
        if exp_num == 1
            ylabel(ax, 'Two-stage t');
        end
    end
end
profile_legend = legend(handles, {'Aperiodic-adjusted power', 'Raw power'}, 'Orientation', 'horizontal', ...
       'Box', 'off', 'TextColor', style.ink, 'FontName', style.font, 'FontSize', style.font_size);
profile_legend.Layout.Tile = 'south';
end


function mark_cluster_peak(ax, profile, measure, range, bar_y, m, style)
% A tick across the cluster bar at the frequency with the largest t. Only the
% aperiodic-adjusted (upper) bar is labelled, above the bar; in every panel the
% raw-power cluster peaks at the same frequency, which the caption states.
in_cluster = profile.freq >= range(1) & profile.freq <= range(2);
in_range = profile(in_cluster, :);
[~, peak] = max(in_range.(measure));
peak_freq = in_range.freq(peak);
plot(ax, [peak_freq peak_freq], bar_y + [-0.22 0.22], '-', 'Color', style.ink, 'LineWidth', 1.2);
if m == 1
    text(ax, peak_freq, bar_y + 0.42, sprintf('%.1f Hz', peak_freq), 'Color', style.ink, ...
         'FontName', style.font, 'FontSize', style.font_size - 1.5, 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom');
end
end


function fig = figure3_estimators(cfg, style)
% Exp 2 retention: two-stage slope of raw and aperiodic-adjusted theta under
% each spectral estimator, ordered from the wavelet analysis to van Engen et
% al.'s single Hann taper. Reads the same rows as Table S1.
load_result = @(name) normalise_covariates(readtable(fullfile(cfg.results_dir, name), 'TextType', 'string'));
exp2 = @(t) t(t.experiment == 2, :);
fourier = exp2(load_result('fourier_check.csv'));
weighted = exp2(load_result('time_weighting.csv'));
is_it_theta = exp2(readtable(fullfile(cfg.results_dir, 'is_it_theta.csv'), 'TextType', 'string'));
is_it_theta = is_it_theta(is_it_theta.window == "delay", :);
main = exp2(readtable(fullfile(cfg.results_dir, 'main_results.csv'), 'TextType', 'string'));

% {label, adjusted row, raw row}, top to bottom
ROWS = {
    "Morlet wavelets (primary)", pick_test(is_it_theta, "theta (corrected)"), ...
        main(main.measure == "theta_uncorrected" & main.test == "two-stage", :)
    "Morlet, Hann^2-weighted", find_row(weighted, "hann_theta_specparam", "", "two-stage"), ...
        find_row(weighted, "hann_theta_uncorrected", "", "two-stage")
    "Multitaper (3 tapers)", find_row(fourier, "delay_theta_specparam", "", "two-stage", "multitaper"), ...
        find_row(fourier, "delay_theta_uncorrected", "", "two-stage", "multitaper")
    "Single Slepian taper", find_row(fourier, "delay_theta_specparam", "", "two-stage", "slepian1"), ...
        find_row(fourier, "delay_theta_uncorrected", "", "two-stage", "slepian1")
    "Hann periodogram", find_row(fourier, "delay_theta_specparam", "", "two-stage", "hann"), ...
        find_row(fourier, "delay_theta_uncorrected", "", "two-stage", "hann")
    };
MEASURE_OFFSETS = [0.17 -0.17];          % adjusted above raw within each row
MARKERS = ["o", "s"];
X_LIMITS = [-0.03 0.085];
P_LABEL_X = 0.084;
n_rows = size(ROWS, 1);
fig = new_figure(style, 6, 3.4);
ax = axes(fig);
style_axes(ax, style);
set(ax, 'Layer', 'bottom');              % gridlines behind the data
xline(ax, 0, 'Color', style.baseline, 'LineWidth', 1);
handles = gobjects(1, 2);
for r = 1:n_rows
    y = n_rows - r + 1;
    for m = 1:2
        result = ROWS{r, 1 + m};
        assert(height(result) == 1, 'figure3: %d rows for %s', height(result), ROWS{r, 1});
        colour = style.summary(m, :);
        handles(m) = errorbar(ax, result.mean, y + MEASURE_OFFSETS(m), [], [], ...
            result.mean - result.ci_low, result.ci_high - result.mean, MARKERS(m), 'Color', colour, ...
            'MarkerFaceColor', marker_fill(result.p, colour), 'MarkerSize', 5, 'LineWidth', 1.2, 'CapSize', 3);
        text(ax, P_LABEL_X, y + MEASURE_OFFSETS(m), p_label(result.p), 'Color', colour, ...
             'FontName', style.font, 'FontSize', style.font_size - 1, 'HorizontalAlignment', 'right');
    end
end
set(ax, 'YLim', [0.45 n_rows + 0.55], 'XLim', X_LIMITS, 'XTick', -0.02:0.02:0.06, ...
    'YTick', 1:n_rows, 'YTickLabel', flip(string(ROWS(:, 1))), 'YGrid', 'off', 'XGrid', 'on');
xlabel(ax, 'Slope (items correct per SD of theta) and 95% CI', 'Color', style.secondary_ink);
title(ax, 'Experiment 2 Retention', 'FontWeight', 'normal', 'Color', style.ink, ...
      'FontSize', style.font_size * 1.3);
legend(handles, {'Aperiodic-adjusted theta', 'Raw theta'}, 'Location', 'southoutside', ...
       'Orientation', 'horizontal', 'Box', 'off', 'TextColor', style.ink, ...
       'FontName', style.font, 'FontSize', style.font_size);
end


function fig = figure4_vanengen(cfg, style)
% One panel per experiment x interval (2 x 2, as in Figure 2).
% Rows that do not apply to a window (the cue baseline contains the pre-array
% window, and van Engen et al. never applied it there) are marked n/a.
prearray = readtable(fullfile(cfg.results_dir, 'prearray_theta.csv'), 'TextType', 'string');
is_it_theta = readtable(fullfile(cfg.results_dir, 'is_it_theta.csv'), 'TextType', 'string');
mechanism = readtable(fullfile(cfg.results_dir, 'baseline_mechanism.csv'), 'TextType', 'string');
% Peak-absent participants = those outside van Engen et al.'s own theta group (s10 G)
peaks = readtable(fullfile(cfg.results_dir, 'peak_criteria.csv'), 'TextType', 'string');
no_peak = peaks(peaks.test == "van Engen theta group: false", :);
rows = {
    "Primary (band mean)",                  @(e, w) pick(is_it_theta, e, "window", w, "test", "theta (corrected)")
    "Their measure (area under the curve)", @(e, w) pick(prearray, e, "predictor", w + "_theta_specparam_auc", "test", "two-stage")
    "Peak-absent participants",             @(e, w) pick(no_peak, e, "window", w)
    "Fit-quality exclusion",                @(e, w) pick(prearray, e, "predictor", w + "_theta_specparam", "test", "two-stage, R2 exclusion")
    "Cue-period baseline subtracted",       @(e, w) retention_only(w, @() pick(prearray, e, "predictor", "vanengen_theta_auc", "test", "two-stage"))
    "Cue-period theta as covariate",        @(e, w) retention_only(w, @() pick(mechanism, e, "measure", "theta_specparam_auc", "covariates", "cue_baseline_theta_specparam_auc"))
    "Combined: baseline + exclusion",      @(e, w) retention_only(w, @() pick(prearray, e, "predictor", "vanengen_theta_auc", "test", "two-stage, combined"))
    "Combined, without baseline",           @(e, w) retention_only(w, @() pick(prearray, e, "predictor", "delay_theta_specparam_auc", "test", "two-stage, combined"))
    };
% 2 x 2, as in Figure 2: rows = experiments, columns = intervals.
PANELS = struct('exp_num', {1, 1, 2, 2}, 'window', {"delay", "prearray", "delay", "prearray"}, ...
                'title', {"Experiment 1, retention", "Experiment 1, pre-array", ...
                          "Experiment 2, retention", "Experiment 2, pre-array"});
n_rows = size(rows, 1);
fig = new_figure(style, 7.5, 6.6);
layout = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:numel(PANELS)
    panel = PANELS(k);
    ax = nexttile(layout);
    style_axes(ax, style);
    xline(ax, 0, 'Color', style.baseline, 'LineWidth', 1);
    for r = 1:n_rows
        y = n_rows - r + 1;
        result = rows{r, 2}(panel.exp_num, panel.window);
        if isempty(result)
            text(ax, 0.03, y, 'n/a', 'Color', style.muted, 'FontName', style.font, ...
                 'FontSize', style.font_size, 'HorizontalAlignment', 'center');
            continue
        end
        marker_face = marker_fill(result.p, style.summary(panel.exp_num, :));
        errorbar(ax, result.mean, y, [], [], result.mean - result.ci_low, result.ci_high - result.mean, ...
            'o', 'Color', style.summary(panel.exp_num, :), 'MarkerFaceColor', marker_face, ...
            'MarkerSize', 4.5, 'LineWidth', 1.2, 'CapSize', 4);
        text(ax, 0.118, y, p_label(result.p), 'Color', style.secondary_ink, 'FontName', style.font, ...
             'FontSize', style.font_size - 1, 'HorizontalAlignment', 'right');
    end
    set(ax, 'YLim', [0.4 n_rows + 1.1], 'XLim', [-0.05 0.12], 'XTick', [-0.05 0 0.05], ...
        'YTick', 1:n_rows, 'YGrid', 'off');
    if mod(k, 2) == 1
        set(ax, 'YTickLabel', flip(string(rows(:, 1))));
    else
        set(ax, 'YTickLabel', []);
    end
    title(ax, panel.title, 'FontWeight', 'normal', 'Color', style.ink, 'FontSize', style.font_size * 1.3);
end
xlabel(layout, 'Slope (items correct per SD of theta) and 95% CI', ...
       'FontName', style.font, 'FontSize', style.font_size, 'Color', style.secondary_ink);
end


function result = retention_only(window, get_row)
% The cue-baseline rows exist for the retention window only.
if window == "delay"
    result = get_row();
else
    result = [];
end
end


function table1 = table1_specificity(cfg)
% Rows grouped by question; columns = experiment x interval. Each cell: b, p.
% Heading rows have empty cells. Exploratory bands also give Holm-corrected p.
tests = readtable(fullfile(cfg.results_dir, 'is_it_theta.csv'), 'TextType', 'string');
holm = readtable(fullfile(cfg.results_dir, 'exploratory_bands.csv'), 'TextType', 'string');
sensitivity = readtable(fullfile(cfg.results_dir, 'fit_sensitivity.csv'), 'TextType', 'string');
sensitivity = sensitivity(sensitivity.band == "theta", :);
peaks = readtable(fullfile(cfg.results_dir, 'peak_criteria.csv'), 'TextType', 'string');   % s10 G: van Engen's groups
COLUMNS = struct('exp_num', {1, 1, 2, 2}, 'window', {"delay", "prearray", "delay", "prearray"}, ...
                 'name', {"Exp 1 retention", "Exp 1 pre-array", "Exp 2 retention", "Exp 2 pre-array"});

% {row label, how to get the cell}; an empty getter makes a heading row
ROWS = {
    "Theta (primary)",                         @(own) b_and_p(pick_test(own.tests, "theta (corrected)"))
    "Theta controlling for",                   []
    "   alpha",                                @(own) b_and_p(pick_test(own.tests, "theta | alpha"))
    "   exponent + offset",                    @(own) b_and_p(pick_test(own.tests, "corrected theta | exponent + offset"))
    "Theta, peak-absent participants",         @(own) no_peak_cell(own.peaks)
    "Raw theta controlling for exponent + offset", @(own) b_and_p(pick_test(own.tests, "uncorrected theta | exponent + offset"))
    "Exploratory bands (p, Holm p)",           []
    "   alpha",                                @(own) holm_cell(own.holm, "alpha (corrected)")
    "   beta",                                 @(own) holm_cell(own.holm, "beta (corrected)")
    "Aperiodic parameters alone",              []
    "   exponent",                             @(own) b_and_p(pick_test(own.tests, "aperiodic exponent"))
    "   offset",                               @(own) b_and_p(pick_test(own.tests, "aperiodic offset"))
    "Aperiodic model (theta)",                 []
    "   raw power (no adjustment)",            @(own) b_and_p(pick_test(own.sensitivity, "none", 'fit'))
    "   fixed 2-40 Hz (primary)",              @(own) b_and_p(pick_test(own.sensitivity, "fixed 2-40", 'fit'))
    "   fixed 2-30 Hz",                        @(own) b_and_p(pick_test(own.sensitivity, "fixed 2-30", 'fit'))
    "   knee 2-40 Hz",                         @(own) b_and_p(pick_test(own.sensitivity, "knee 2-40", 'fit'))
    };

cells = strings(size(ROWS, 1), numel(COLUMNS));
for c = 1:numel(COLUMNS)
    in_column = @(t) t(t.experiment == COLUMNS(c).exp_num & t.window == COLUMNS(c).window, :);
    own = struct('tests', in_column(tests), 'holm', in_column(holm), 'sensitivity', in_column(sensitivity), ...
                 'peaks', in_column(peaks));
    for r = 1:size(ROWS, 1)
        if ~isempty(ROWS{r, 2})
            cells(r, c) = ROWS{r, 2}(own);
        end
    end
end
table1 = array2table(cells, 'VariableNames', [COLUMNS.name]);
table1 = addvars(table1, string(ROWS(:, 1)), 'Before', 1, 'NewVariableNames', 'Analysis');
end


function fig = figureS1_time_resolved(cfg, style)
% Exp 2 two-stage slope of uncorrected theta (4-7 Hz) in 50-ms bins of the delay
% window (s12), plotted at bin centres, with 95% CI. The Hann^2 weight that a
% Hann-tapered periodogram of the whole window gives each time point is shown
% on the right axis. Descriptive: bins are not tested individually.
profile = readtable(fullfile(cfg.results_dir, 'time_resolved_slope.csv'));
window_ms = cfg.windows.delay;
fig = new_figure(style, 6.5, 3.2);
ax = axes(fig);
style_axes(ax, style);
colour = style.summary(2, :);
yyaxis(ax, 'right');
t = linspace(window_ms(1), window_ms(2), 400);
hann_weight = (0.5 - 0.5 * cos(2 * pi * (t - window_ms(1)) / diff(window_ms))) .^ 2;
plot(ax, t, hann_weight, '--', 'Color', style.muted, 'LineWidth', 1);
set(ax, 'YLim', [0 1.05], 'YColor', style.muted);
ylabel(ax, 'Hann^2 weight', 'Color', style.muted);
yyaxis(ax, 'left');
fill(ax, [profile.bin_centre_ms; flipud(profile.bin_centre_ms)], [profile.ci_low; flipud(profile.ci_high)], ...
     colour, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
yline(ax, 0, 'Color', style.baseline, 'LineWidth', 1);
plot(ax, profile.bin_centre_ms, profile.mean, '-o', 'Color', colour, 'MarkerFaceColor', colour, ...
     'MarkerSize', 3.5, 'LineWidth', 1.2);
set(ax, 'XLim', window_ms, 'YColor', style.secondary_ink);
ylabel(ax, {'Slope (items correct per SD', 'of raw theta)'}, 'Color', style.secondary_ink);
xlabel(ax, 'Time after memory-array onset (ms)', 'Color', style.secondary_ink);
title(ax, 'Experiment 2, retention: raw theta (4-7 Hz) in 50-ms bins', 'FontWeight', 'normal', ...
      'Color', style.ink, 'FontSize', style.font_size * 1.2);
end


function tableS1 = tableS1_estimators(cfg)
% Exp 2 delay results under each spectral estimator. Columns: Morlet (primary,
% s04-s07, s10), Morlet with Hann^2 time weighting (s12), and the Fourier
% estimators (s11). Cells: "b, p"; good - poor cells give p only (the
% difference is in log power, not slope units); "—" where not computed.
load_result = @(name) normalise_covariates(readtable(fullfile(cfg.results_dir, name), 'TextType', 'string'));
fourier = load_result('fourier_check.csv');
weighted = load_result('time_weighting.csv');
is_it_theta = readtable(fullfile(cfg.results_dir, 'is_it_theta.csv'), 'TextType', 'string');
main = readtable(fullfile(cfg.results_dir, 'main_results.csv'), 'TextType', 'string');
mechanism = load_result('baseline_mechanism.csv');
peaks = readtable(fullfile(cfg.results_dir, 'peak_criteria.csv'), 'TextType', 'string');
fourier_fit = readtable(fullfile(cfg.results_dir, 'fourier_fit_quality.csv'), 'TextType', 'string');
weighted_fit = readtable(fullfile(cfg.results_dir, 'time_weighting_fit_quality.csv'), 'TextType', 'string');

exp2 = @(t) t(t.experiment == 2, :);
fourier = exp2(fourier); weighted = exp2(weighted); mechanism = exp2(mechanism);
fourier_fit = exp2(fourier_fit);
is_it_theta = exp2(is_it_theta); is_it_theta = is_it_theta(is_it_theta.window == "delay", :);
main = exp2(main); peaks = exp2(peaks); peaks = peaks(peaks.window == "delay", :);
auc = mechanism(mechanism.measure == "theta_specparam_auc", :);
NONE = @() "—";
ESTIMATORS = ["hann", "slepian1", "multitaper"];

% {row label, Morlet cell, Hann^2-weighted Morlet cell, Fourier cell(estimator)}
ROWS = {
    "Aperiodic-adjusted theta", ...
        @() b_and_p(pick_test(is_it_theta, "theta (corrected)")), ...
        @() b_and_p(find_row(weighted, "hann_theta_specparam", "", "two-stage")), ...
        @(e) b_and_p(find_row(fourier, "delay_theta_specparam", "", "two-stage", e))
    "Area under the curve", ...
        @() b_and_p(find_row(auc, "delay_theta_specparam_auc", "", "two-stage")), ...
        @() b_and_p(find_row(weighted, "hann_theta_specparam_auc", "", "two-stage")), ...
        @(e) b_and_p(find_row(fourier, "delay_theta_specparam_auc", "", "two-stage", e))
    "Raw theta", ...
        @() b_and_p(main(main.measure == "theta_uncorrected" & main.test == "two-stage", :)), ...
        @() b_and_p(find_row(weighted, "hann_theta_uncorrected", "", "two-stage")), ...
        @(e) b_and_p(find_row(fourier, "delay_theta_uncorrected", "", "two-stage", e))
    "Good - poor (adjusted theta)", ...
        @() p_label(main.p(main.measure == "theta_specparam" & main.test == "good - poor")), ...
        @() p_label(find_row(weighted, "hann_theta_specparam", "", "good - poor").p), ...
        @(e) p_label(find_row(fourier, "delay_theta_specparam", "", "good - poor", e).p)
    "Cue-period baseline subtracted (AUC)", ...
        @() b_and_p(find_row(auc, "baseline_subtracted", "", "two-stage")), NONE, ...
        @(e) b_and_p(find_row(fourier, "baseline_subtracted", "", "two-stage", e))
    "Cue-period theta as covariate (AUC)", ...
        @() b_and_p(find_row(auc, "delay_theta_specparam_auc", "cue_baseline_theta_specparam_auc", "two-stage")), NONE, ...
        @(e) b_and_p(find_row(fourier, "delay_theta_specparam_auc", "cue_baseline_theta_specparam_auc", "two-stage", e))
    "Reduction from baseline subtraction (paired)", ...
        @() b_and_p(find_row(auc, "slope(delay) - slope(delay - cue)", "", "paired slope difference")), NONE, ...
        @(e) b_and_p(find_row(fourier, "slope(delay) - slope(delay - cue)", "", "paired slope difference", e))
    "Alpha (8-12 Hz)", ...
        @() b_and_p(pick_test(is_it_theta, "alpha (corrected)")), ...
        @() b_and_p(find_row(weighted, "hann_alpha_specparam", "", "two-stage")), ...
        @(e) b_and_p(find_row(fourier, "delay_alpha_specparam", "", "two-stage", e))
    "Theta controlling for alpha", ...
        @() b_and_p(pick_test(is_it_theta, "theta | alpha")), ...
        @() b_and_p(find_row(weighted, "hann_theta_specparam", "hann_alpha_specparam", "two-stage")), ...
        @(e) b_and_p(find_row(fourier, "delay_theta_specparam", "delay_alpha_specparam", "two-stage", e))
    "Theta, 4-6 Hz", ...
        @() b_and_p(find_row(weighted, "low_theta_specparam", "", "two-stage")), ...
        @() b_and_p(find_row(weighted, "hann_low_theta_specparam", "", "two-stage")), ...
        @(e) b_and_p(find_row(fourier, "delay_low_theta_specparam", "", "two-stage", e))
    "No theta peak (Welch-based)", ...
        @() b_and_p_n(find_row(weighted, "theta_specparam", "", "participants without a Welch theta peak")), ...
        @() b_and_p_n(find_row(weighted, "hann_theta_specparam", "", "participants without a Welch theta peak")), ...
        @(e) b_and_p_n(fourier(fourier.estimator == e & startsWith(fourier.test, "participants without a Welch"), :))
    "Peak-present participants", ...
        @() b_and_p_n(peaks(peaks.test == "van Engen theta group: true", :)), ...
        @() b_and_p_n(find_row(weighted, "hann_theta_specparam", "", "van Engen theta group: true")), ...
        @(e) b_and_p_n(fourier(fourier.estimator == e & fourier.test == "van Engen theta group: true", :))
    "Peak-absent participants", ...
        @() b_and_p_n(peaks(peaks.test == "van Engen theta group: false", :)), ...
        @() b_and_p_n(find_row(weighted, "hann_theta_specparam", "", "van Engen theta group: false")), ...
        @(e) b_and_p_n(fourier(fourier.estimator == e & fourier.test == "van Engen theta group: false", :))
    "Median single-trial R^2", ...
        @() apa_number(weighted_fit.median_r_squared(weighted_fit.weighting == "flat")), ...
        @() apa_number(weighted_fit.median_r_squared(weighted_fit.weighting == "hann_squared")), ...
        @(e) apa_number(fourier_fit.median_r_squared_delay(fourier_fit.estimator == e))
    "r with Morlet (adjusted theta)", NONE, ...
        @() apa_number(tanh(find_row(weighted, "r(Hann^2, Morlet) theta specparam, Fisher z", "", ...
                                     "within-person correlation").mean)), ...
        @(e) apa_number(tanh(fourier.mean(fourier.estimator == e & ...
                 startsWith(fourier.predictor, "r(" + e + ", Morlet) theta specparam"))))
    };
cells = strings(size(ROWS, 1), 2 + numel(ESTIMATORS));
for r = 1:size(ROWS, 1)
    cells(r, 1) = ROWS{r, 2}();
    cells(r, 2) = ROWS{r, 3}();
    for e = 1:numel(ESTIMATORS)
        cells(r, 2 + e) = ROWS{r, 4}(ESTIMATORS(e));
    end
end
tableS1 = array2table([string(ROWS(:, 1)), cells], 'VariableNames', ...
    {'Analysis', 'Morlet (primary)', 'Morlet, Hann^2-weighted', 'Hann periodogram', ...
     'Single Slepian taper', 'Multitaper (3 tapers)'});
end


function row = find_row(table_in, predictor, covariates, test, estimator)
% The one row matching predictor, covariates and test (and estimator, for s11).
match = table_in.predictor == predictor & table_in.covariates == covariates & table_in.test == test;
if nargin == 5
    match = match & table_in.estimator == estimator;
end
assert(nnz(match) == 1, 'find_row: %d rows for %s | %s (%s)', nnz(match), predictor, covariates, test);
row = table_in(match, :);
end


function table_in = normalise_covariates(table_in)
% Empty covariate cells are read as missing; compare them as "".
table_in.covariates(ismissing(table_in.covariates)) = "";
end


function text_value = b_and_p_n(row)
assert(height(row) == 1, 'b_and_p_n: %d rows', height(row));
text_value = b_and_p(row) + " (n = " + row.n + ")";
end


function row = pick_test(table_in, value, column)
if nargin < 3, column = 'test'; end
row = table_in(table_in.(column) == value, :);
assert(height(row) == 1, 'pick_test: %d rows for %s', height(row), value);
end


function text_value = b_and_p(row)
text_value = apa_number(row.mean) + ", " + p_label(row.p);
end


function text_value = no_peak_cell(peaks)
% Participants outside van Engen et al.'s own theta-peak group (lib/vanengen_groups).
row = peaks(peaks.test == "van Engen theta group: false", :);
assert(height(row) == 1, 'no_peak_cell: %d rows', height(row));
text_value = b_and_p(row) + " (n = " + row.n + ")";
end


function text_value = holm_cell(holm, test)
row = pick_test(holm, test);
text_value = b_and_p(row) + ", Holm " + p_label(row.p_holm);
end


function write_markdown_table(table_in, file)
% The table as Markdown, for pasting into a document.
names = string(table_in.Properties.VariableNames);
lines = ["| " + strjoin(names, " | ") + " |"; "|" + strjoin(repmat("---", 1, numel(names)), "|") + "|"];
for r = 1:height(table_in)
    values = string(table_in{r, :});
    values(1) = strrep(values(1), "   ", "&emsp;");
    lines(end+1) = "| " + strjoin(values, " | ") + " |"; %#ok<AGROW>
end
writelines(lines, file);
end


function text_value = apa_number(value)
text_value = regexprep(sprintf('%.3f', value), '^(-?)0\.', '$1.');
end


function fill = marker_fill(p, colour)
% Filled marker for p < .05, open (white) otherwise.
if p < .05
    fill = colour;
else
    fill = [1 1 1];
end
end


function label = p_label(p)
if p < .001
    label = "p < .001";
else
    label = "p = " + regexprep(sprintf('%.3f', p), '^0', '');
end
end


function row = pick(table_in, exp_num, varargin)
% The one row of table_in for this experiment matching the name/value pairs.
match = table_in.experiment == exp_num;
for k = 1:2:numel(varargin)
    match = match & table_in.(varargin{k}) == varargin{k + 1};
end
assert(nnz(match) == 1, 'pick: %d rows match', nnz(match));
row = table_in(match, :);
end


function participants = unique_participants(cfg, exp_num)
participants = cfg.exp(exp_num).published_participants;
end


function fig = new_figure(style, width_in, height_in)
fig = figure('Units', 'inches', 'Position', [1 1 width_in height_in], 'Color', 'w', 'Visible', 'off');
set(fig, 'DefaultAxesFontName', style.font, 'DefaultAxesFontSize', style.font_size, ...
    'DefaultTextFontName', style.font, 'DefaultTextFontSize', style.font_size);
end


function style_axes(ax, style)
hold(ax, 'on');
set(ax, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 0.75, 'XColor', style.secondary_ink, ...
    'YColor', style.secondary_ink, 'YGrid', 'on', 'GridColor', style.gridline, 'GridAlpha', 1, ...
    'FontName', style.font, 'FontSize', style.font_size, 'Layer', 'top');
end


function save_figure(fig, figure_dir, name)
export_with_retry(@() exportgraphics(fig, fullfile(figure_dir, [name '.pdf']), 'ContentType', 'vector'));
export_with_retry(@() exportgraphics(fig, fullfile(figure_dir, [name '.png']), 'Resolution', 300));
close(fig);
end


function export_with_retry(export)
% OneDrive (or an open viewer) can lock the file for a moment; try a few times.
MAX_ATTEMPTS = 5;
for attempt = 1:MAX_ATTEMPTS
    try
        export();
        return
    catch err
        if attempt == MAX_ATTEMPTS
            rethrow(err);
        end
        pause(2);
    end
end
end


function rgb = hex2rgb(hex)
rgb = sscanf(hex(2:end), '%2x%2x%2x', [1 3]) / 255;
end
