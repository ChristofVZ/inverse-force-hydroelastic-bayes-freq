% ==========================================================================
% Pipeline 3 — Step 05
%
% File:
%   script_inverse_problem_05_build_manuscript_outputs.m
%
% Purpose (REVISION 15): the manuscript figures of the results sections and
% the Section 1 and 4 tables. Every output name starts with its section:
%
%   S1  the ship as a wave sensor
%       S1_fig_setup        set-up sketch: hull, V, headings, sensors
%       S1_fig_response     (a) wave spectra, (b) response per unit wave
%                           over frequency and heading
%       S1_fig_rank         singular values sigma_i/sigma_1 of A_k with the
%                           data noise level (reviewer R2.3)
%       S1_table_rank       effective rank: heading grids, sensors, speed
%       S1_table_dimensions sensing arrangement and problem dimensions
%   S2  Tikhonov = SBE, and why a prior
%       S2_fig_why_prior    polar: simulated, LS, Tik-0, SBE AR(1), AR(2)
%       (the equivalence and timing tables: Scripts 06 and 07)
%   S3  hyperparameters
%       S3_fig_selection    error and selection criteria against q
%   S4  sea state and forward speed
%       S4_table_sea_state_speed  spectrum, Hs, Tp and mean-direction errors
%       S4_fig_polar_speeds polar, SBE at U = 0, 5, 10 m/s
%       S4_fig_slices       direction at the peak and frequency slices
%   S5  robustness
%       S5_fig_model_error  error against the size of the inverse-model error
%   S6  uncertainty of the sequential estimate
%       S6_fig_uncertainty  posterior +-2 sigma against record scatter and truth
%       S6_table_coverage   fraction of lines inside the +-2 sigma bounds
%
% Every figure is saved twice:
%   paper    figures/<name>.pdf (+ .png): no titles, panel letters, final
%            printed width, 9-pt text, legends above the plot area; plus
%            figures/<name>.tex, the complete LaTeX figure environment.
%   working  figures/working/<name>.png: titles, for looking at results.
% All outputs: diagnostics/03_solve_inverse_problem/manuscript/{figures,tables}
% (Script 06 writes its tables to the same folder).
%
% One record is shown in the polar plots: the one with the median error of
% SBE AR(2) (stated in the caption). Errors: relative Frobenius error of
% S(omega, beta) in the absolute frequency domain, estimate clipped at 0.
% ==========================================================================

%% Housekeeping
clearvars; close all; clc;
fprintf('============================================================\n');
fprintf('SCRIPT 05: manuscript figures and Table 1\n');
fprintf('============================================================\n');

%% Locate repository root
this_file = mfilename('fullpath');
if isempty(this_file)
    try
        this_file = matlab.desktop.editor.getActiveFilename;
    catch
        this_file = fullfile(pwd, 'unknown');
    end
end
start_dir = fileparts(this_file);
repo_root = start_dir;
while ~isfile(fullfile(repo_root, '.project-root.txt'))
    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error('Could not find project root above: %s', start_dir);
    end
    repo_root = parent;
end
fprintf('Project root: %s\n', repo_root);

%% Paths and catalog
data_inverse = fullfile(repo_root, 'data', '03_solve_inverse_problem');
addpath(fullfile(repo_root, 'src', '03_solve_inverse_problem', 'solvers'));
rehash path;
if exist('map_encounter_to_absolute', 'file') ~= 2
    error(['map_encounter_to_absolute.m not found. Extract the full code zip ' ...
           'again (all folders), then run: clear functions; rehash']);
end
catalog_file = fullfile(data_inverse, 'data_inverse_problem_04_results_catalog_default.mat');
if ~isfile(catalog_file)
    error('Missing Script 04 catalog (run Script 04 first):\n  %s', catalog_file);
end
S = load(catalog_file, 'solver_catalog');
C = S.solver_catalog;
C.CaseID = string(C.CaseID);
C.Solver = string(C.Solver);
C.SelectionMode = string(C.SelectionMode);
C.ResultFile = string(C.ResultFile);
C.StudyTags = string(C.StudyTags);
if ~ismember('BaseID', C.Properties.VariableNames)
    C.BaseID = regexprep(C.CaseID, '_r\d+$', '');
end
C.BaseID = string(C.BaseID);

manuscript_root = fullfile(repo_root, 'manuscript');
dirs.paper = fullfile(manuscript_root, 'figures');
dirs.working = fullfile(manuscript_root, 'figures', 'working');
dirs.table = fullfile(manuscript_root, 'tables');
for f = string(struct2cell(dirs)).'
    if ~isfolder(f), mkdir(f); end
end

%% Style
paper = struct();
paper.visible = 'off';
paper.resolution = 300;
% REVISION 20: the case studies use covariance matching: a q_k per line,
% starting from the discrepancy q, equal weights (Script 03 noise study,
% adapt_cm; AR(1) only). Tikhonov/LS panels fall back to the discrepancy
% principle (no noise study). Part B reports SBE AR(1) only.
paper.mode = "adapt_cm";                % selection rule shown (SBE)
paper.best = "best_equal";              % best q (refined, equal weights)
paper.rule_text = 'aCM (adaptive $q$, covariance matching)';   % REVISION 21: strategy names
paper.dir_mirror = true;                % directional plots over 90-270 deg (mirror of 90-180)
paper.sbe = "sbe_rw";                   % SBE AR(1) (the adaptive q_k exists for AR(1) only)
paper.main = "sbe_rw";                  % the estimator of the case-study figures
paper.log_decades = 2;                  % colour range of the polar plots (REVISION 19: 2, was 3)
paper.slice_decades = 2;                % spectra on a log scale over 2 decades below the peak (REVISION 19, was 3)
paper.q_range = [1e-6 1e18];            % S3 selection figure: q axis (beyond it the arithmetic breaks down)
paper.bow_at_positive_x = true;         % beam model: bow at the +x end (set-up sketch)
paper.width_cm = 16;                    % printed width of a full-width figure
paper.font_pt = 9;                      % text size in the printed figure
paper.working_font = 13;

ref.spread_U = ["SS_Tp09_U000_spread_SNR20_Nm08_Nb037_mu1", ...
                "SS_Tp09_U005_spread_SNR20_Nm08_Nb037_mu1", ...
                "SS_Tp09_U010_spread_SNR20_Nm08_Nb037_mu1"];
ref.U = [0 5 10];
ref.no_smoothing = "HP_Tp09_U000_spread_SNR20_Nm08_Nb037";   % mu = 0: LS, Tik-0
ref.slice_beta = [120 150 180];
ref.single_U0 = ["SS_Tp05_U000_single_SNR20_Nm08_Nb001", ...
                 "SS_Tp09_U000_single_SNR20_Nm08_Nb001", ...
                 "SS_Tp15_U000_single_SNR20_Nm08_Nb001"];
ref.grid = ["SS_Tp09_U000_spread_SNR20_Nm08_Nb037_mu1", ...    % 5 deg
            "HP_Tp09_U000_spread_SNR20_Nm08_Nb019_mu1", ...    % 10 deg
            "HP_Tp09_U000_spread_SNR20_Nm08_Nb013_mu1"];       % 15 deg
ref.grid_deg = [5 10 15];
ref.noise_segments = [100 20];         % data noise level 1/sqrt(N_s): effective-rank tolerance
ref.sensor_counts = [2 4 6 8];
ref.selection = [ref.single_U0(2), ref.spread_U(1)];   % Tp 9 s, U = 0: unidirectional, spread

%% Data for the figures (loaded once, drawn twice)
fprintf('\nLoading results...\n');
D1 = []; D2 = []; D3 = [];
try
    [id, r] = local_median_record(C, ref.spread_U(1), paper.main, paper.mode);
    D1.R = local_load_case(C, id);
    D1.id = id; D1.r = r; D1.n = local_n_records(C, ref.spread_U(1));
    id0 = ref.no_smoothing + sprintf("_r%02d", r);
    D1.R0 = local_load_case(C, id0); D1.id0 = id0;
catch ME
    warning('Figure 1 data: %s', ME.message); D1 = [];
end
try
    D2.R = cell(3, 1); D2.id = strings(3, 1); D2.r = zeros(3, 1);
    for i = 1:3
        [D2.id(i), D2.r(i)] = local_median_record(C, ref.spread_U(i), paper.main, paper.mode);
        D2.R{i} = local_load_case(C, D2.id(i));
    end
    D2.n = local_n_records(C, ref.spread_U(1));
catch ME
    warning('Figure 2 data: %s', ME.message); D2 = [];
end
try
    D3 = local_slice_data(C, ref, paper.main, paper.mode);
catch ME
    warning('Figure 3 data: %s', ME.message); D3 = [];
end

try
    D0 = local_sensing_data(C, ref);
catch ME
    warning('Figure 0 data: %s', ME.message); D0 = [];
end
try
    D5 = local_selection_data(C, ref, paper);
catch ME
    warning('Selection figure data: %s', ME.message); D5 = [];
end
D7 = {}; D8 = {};
for tg = ["RB_model_error", "RB_tp05_model_error"]       % T_p = 9 s and 5 s
    try
        D7{end+1} = local_model_error_data(C, paper, repo_root, tg); %#ok<SAGROW>
    catch ME
        warning('Model-error figure data (%s): %s', tg, ME.message);
    end
end
try
    D9 = local_bimodal_data(C, paper);
catch ME
    warning('Two-peaked sea figure data: %s', ME.message); D9 = [];
end
for tg = ["RB_modes", "RB_u10_modes"]                     % U = 0 and 10 m/s
    try
        D8{end+1} = local_modes_data(C, paper, repo_root, tg); %#ok<SAGROW>
    catch ME
        warning('Modes figure data (%s): %s', tg, ME.message);
    end
end
try
    D6 = local_uncertainty_data(C, ref, paper);
catch ME
    warning('Uncertainty figure data: %s', ME.message); D6 = [];
end
try
    D4 = local_rank_data(C, ref);
catch ME
    warning('Figure 4 data: %s', ME.message); D4 = [];
end
% REVISION 18: noise model x rule study (Script 03, result.noise_study)
try
    D10 = local_adaptive_data(C);
catch ME
    warning('Adaptive-q figure data: %s', ME.message); D10 = [];
end
% REVISION 21: optional diagnostic row of the adaptive-q figure (the
% unidirectional sea with T_p = 5 s at U = 10 m/s). Off for the paper.
show_short_row = false;
if ~isempty(D10) && show_short_row
    try
        D10.short = local_adaptive_short_data(C, "SS_Tp05_U010_single_SNR20_Nm08_Nb001", repo_root);
    catch ME
        warning('Adaptive-q figure, T_p = 5 s row: %s', ME.message); D10.short = [];
    end
end
try
    D12 = local_tradeoff_data(C, ref, paper);       % REVISION 19: Part A, the trade-off
catch ME
    warning('Trade-off figure data: %s', ME.message); D12 = [];
end
try
    D11 = local_noise_bounds_data(C, ref);
catch ME
    warning('Noise-bounds figure data: %s', ME.message); D11 = [];
end

%% Figures
for style = ["working", "paper"]
    % setup figure dropped: sensors are now drawn in the beam figure (a)
    % REVISION 22: response map and singular values in one figure, sharing
    % the frequency axis (former S1_fig_response and S1_fig_rank)
    if ~isempty(D0) && ~isempty(D4), local_fig_sensing(D0, D4, ref, paper, style, dirs); end
    if ~isempty(D1), local_fig1(D1, C, paper, style, dirs); end
    if ~isempty(D2), local_fig2(D2, C, ref, paper, style, dirs); end
    if ~isempty(D3), local_fig3(D3, ref, paper, style, dirs); end
    if ~isempty(D5), local_fig_selection(D5, paper, style, dirs); end
    if ~isempty(D6), local_fig_uncertainty(D6, paper, style, dirs); end
    if ~isempty(D7), local_fig_model_error(D7, paper, style, dirs); end   % rows: T_p = 9, 5 s
    if ~isempty(D8), local_fig_modes(D8(end), paper, style, dirs); end     % REVISION 22: U = 10 m/s row only
    % REVISION 22: one figure for the two-peaked sea (former S2_fig_adaptive
    % and S5_fig_bimodal), same record (median aCM record) in every panel
    if ~isempty(D9) && ~isempty(D10), local_fig_two_peaked(D9, D10, paper, style, dirs); end
    if ~isempty(D11), local_fig_noise_bounds(D11, paper, style, dirs); end
    if ~isempty(D12), local_fig_tradeoff(D12, paper, style, dirs); end
end

%% Sensor positions for the TikZ beam figure (S0_fig_beam_model.tex):
% positions along the beam as fractions 0..1 of its length, as a LaTeX list.
if ~isempty(D0)
    fid = fopen(fullfile(dirs.table, 'S0_sensor_positions.tex'), 'w');
    fr = (D0.x_sensor(:).' - D0.x_beam(1)) / D0.L;
    fprintf(fid, '%% Generated by script_inverse_problem_05_build_manuscript_outputs.m\n');
    fprintf(fid, '%% sensor positions x [m]: %s (beam from %.1f to %.1f m)\n', ...
        mat2str(round(D0.x_sensor(:).', 1)), D0.x_beam(1), D0.x_beam(2));
    fprintf(fid, '\\def\\sensorlist{%s}\n', strjoin(compose('%.4f', fr), ','));
    fclose(fid);
end

%% Table S — sensing arrangement and dimensions (reviewer R2.3)
if ~isempty(D0) && ~isempty(D4)
    local_write_sensing_table(D0, D4, ref, fullfile(dirs.table, 'S1_table_dimensions'));
end

%% Section 6 table — coverage of the SBE error bounds, median [min, max] over the records
fprintf('S6 table: coverage of the +-2 sigma bounds\n');
CV = C(contains(C.StudyTags, "SS_") & ismember(C.Solver, paper.sbe) & ...
    C.SelectionMode == paper.mode & isfinite(C.Coverage2sd), :);
if ~isempty(CV)
    [g, KC] = findgroups(CV(:, {'SeaType', 'Tp', 'U', 'Solver'}));
    KC.N = splitapply(@numel, CV.Coverage2sd, g);
    KC.CoverageMedian = splitapply(@median, CV.Coverage2sd, g);
    KC.CoverageMin = splitapply(@min, CV.Coverage2sd, g);
    KC.CoverageMax = splitapply(@max, CV.Coverage2sd, g);
    writetable(KC, fullfile(dirs.table, 'S6_table_coverage.csv'));
    local_write_coverage_tex(KC, fullfile(dirs.table, 'S6_table_coverage.tex'));
    disp(KC);
end

%% Section 4 table — sea state and forward speed, median [min, max] over the records
fprintf('S4 table: sea state and speed\n');
SS = C(contains(C.StudyTags, "SS_") & ismember(C.Solver, paper.sbe) & ...
    ismember(C.SelectionMode, [paper.mode, paper.best]), :);
SS.TpRelError = abs(SS.OmegaPeakTrue ./ SS.OmegaPeakEstimate - 1);   % Tp = 2 pi / omega_p
SS.DirErrDeg = abs(SS.BetaMeanErrorDeg);
[g, K] = findgroups(SS(:, {'BaseID', 'SeaType', 'Tp', 'U', 'Solver', 'SelectionMode'}));
K.N = splitapply(@numel, SS.SpectrumRelError, g);
for v = ["SpectrumRelError", "HsRelError", "TpRelError", "DirErrDeg"]
    x = SS.(v);
    K.(v + "Median") = splitapply(@median, x, g);
    K.(v + "Min") = splitapply(@min, x, g);
    K.(v + "Max") = splitapply(@max, x, g);
end
K = sortrows(K, {'SeaType', 'Tp', 'U', 'Solver', 'SelectionMode'}, ...
    {'descend', 'ascend', 'ascend', 'ascend', 'ascend'});
writetable(K, fullfile(dirs.table, 'S4_table_sea_state_speed_long.csv'));
local_write_table_s4_tex(K, paper.mode, fullfile(dirs.table, 'S4_table_sea_state_speed.tex'), paper);
disp(K(K.SelectionMode == paper.mode, {'SeaType', 'Tp', 'U', 'Solver', 'N', ...
    'SpectrumRelErrorMedian', 'HsRelErrorMedian', 'TpRelErrorMedian', 'DirErrDegMedian'}));

fprintf('\n============================================================\n');
fprintf('SCRIPT 05 COMPLETE\n');
fprintf('Paper figures + .tex : %s\n', dirs.paper);
fprintf('Working figures      : %s\n', dirs.working);
fprintf('Tables               : %s\n', dirs.table);
fprintf('============================================================\n');

%% ========================================================================
% Figures
% ========================================================================
function local_fig1(D, C, paper, style, dirs)
    % Why a smoothness prior: polar plots in one row.
    R = D.R; R0 = D.R0;
    items = {"Simulated", R.truth.sdir_on_inverse_grid, "", ""};
    if ~isempty(R0)
        items(end+1,:) = {"LS (no prior)", local_spectrum(R0, "ls", "direct"), R0.case.id, "ls"};
        items(end+1,:) = {"Tik-0 (no frequency coupling)", local_spectrum(R0, "tik0", paper.mode), R0.case.id, "tik0"};
    end
    items(end+1,:) = {"SBE", local_spectrum(R, paper.main, paper.mode), D.id, paper.main};
    n = size(items, 1);
    vmax = max(R.truth.sdir_on_inverse_grid(:));
    wmax = local_energy_extent(R.inverse.omega_abs, R.truth.sdir_on_inverse_grid, R.inverse.beta_rad);
    clim_log = log10(vmax) + [-paper.log_decades 0];
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.30, [60 60 330*n 430]);
    tl = tiledlayout(fig, 1, n, 'TileSpacing', 'tight', 'Padding', 'tight');
    for k = 1:n
        ax = nexttile(tl);
        local_polar(ax, R.inverse.omega_abs, R.inverse.beta_deg, items{k,2}, clim_log, wmax, fs);
        if style == "working"
            title(ax, items{k,1}, 'Interpreter', 'latex', 'FontSize', fs);
            if strlength(items{k,3}) > 0
                text(ax, 0.5, -0.04, local_err_note(C, items{k,3}, items{k,4}, ...
                    local_mode_of(items{k,4}, paper.mode)), 'Units', 'normalized', ...
                    'Interpreter', 'latex', 'HorizontalAlignment', 'center', 'FontSize', fs - 1);
            end
        else
            local_panel_letter(ax, k, fs);
        end
    end
    local_add_colorbar(ax, fs);
    if style == "working"
        title(tl, sprintf(['$T_p = 9$ s, spread, $U = 0$; record %d of %d (median error of ' ...
            'the SBE)'], D.r, D.n), ...
            'Interpreter', 'latex', 'FontSize', fs);
    end
    name = 'S2_fig_why_prior';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        parts = strings(0, 1);
        for k = 1:n
            if strlength(items{k,3}) == 0
                parts(end+1) = sprintf('(%s) simulated', char('a' + k - 1)); %#ok<AGROW>
            else
                e = local_catalog_value(C, items{k,3}, items{k,4}, ...
                    local_mode_of(items{k,4}, paper.mode), 'SpectrumRelError');
                parts(end+1) = sprintf('(%s) %s, $\\varepsilon_S = %s$', char('a' + k - 1), ...
                    local_label_tex(items{k,1}), local_num(e)); %#ok<AGROW>
            end
        end
        cap = sprintf(['Directional spectrum of a spread sea, $T_p = 9$~s, $U = 0$, in polar ' ...
            'form (radius: absolute frequency $\\omega$ in rad/s; angle: heading, head seas at ' ...
            '$180^\\circ$ on the left; the folded estimate is shown per side and mirrored about ' ...
            '$180^\\circ$, since port and starboard are not distinguished): %s. Colour: ' ...
            '$\\log_{10} S(\\omega,\\beta)$ with $S$ in m$^2$\\,s\\,rad$^{-2}$, over %d decades below ' ...
            'the simulated maximum; values outside this range, including zero and negative values ' ...
            'of the unclipped estimates, are shown in the end colours. Median record of the SBE ' ...
            '(%d of %d).'], strjoin(parts, '; '), paper.log_decades, D.r, D.n);
        cap = local_rule_text(cap, paper);   % REVISION 22
        local_write_figure_tex(dirs.paper, name, cap, 'fig:why_smoothness');
    end
    close(fig);
end

function local_fig2(D, C, ref, paper, style, dirs)
    % REVISION 20: SBE at zero and forward speed: 2 x 3 polar grid, columns
    % U = 0, 5, 10 m/s; top row simulated, bottom row SBE (case-study rule).
    vmax = 0; wmax = 0;
    for i = 1:3
        R = D.R{i};
        vmax = max(vmax, max(R.truth.sdir_on_inverse_grid(:)));
        wmax = max(wmax, local_energy_extent(R.inverse.omega_abs, ...
            R.truth.sdir_on_inverse_grid, R.inverse.beta_rad));
    end
    clim_log = log10(vmax) + [-paper.log_decades 0];
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.62, [60 60 1100 720]);
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'tight', 'Padding', 'tight');
    errs = strings(1, 3);
    for row = 1:2
        for i = 1:3
            R = D.R{i};
            ax = nexttile(tl);
            if row == 1
                Sx = R.truth.sdir_on_inverse_grid;
            else
                Sx = local_spectrum(R, paper.main, paper.mode);
                e = local_catalog_value(C, D.id(i), paper.main, paper.mode, 'SpectrumRelError');
                errs(i) = local_num(e);
            end
            local_polar(ax, R.inverse.omega_abs, R.inverse.beta_deg, Sx, clim_log, wmax, fs);
            if style == "working"
                if row == 1, title(ax, sprintf('$U = %g$ m/s', ref.U(i)), 'Interpreter', 'latex', 'FontSize', fs + 1); end
            else
                local_panel_letter(ax, 3*(row-1) + i, fs);
            end
        end
    end
    local_add_colorbar(ax, fs);
    name = 'S4_fig_polar_speeds';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        cap = sprintf(['Spread sea, $T_p = 9$~s, at $U = 0$, 5 and 10~m/s (columns): ' ...
            '(a)--(c) simulated, (d)--(f) SBE ($\\varepsilon_S = %s$, $%s$ and $%s$; median ' ...
            'records %d, %d and %d of %d). Polar form as in Fig.~\\ref{fig:why_smoothness}; ' ...
            'radius: absolute wave frequency.'], errs(1), errs(2), errs(3), ...
            D.r(1), D.r(2), D.r(3), D.n);
        cap = local_rule_text(cap, paper);   % REVISION 22
        local_write_figure_tex(dirs.paper, name, cap, 'fig:sbe_speeds', 1.0);
    end
    close(fig);
end

function local_fig3(D, ref, paper, style, dirs)
    % Slices: direction at the peak (column 1) and frequency at three
    % headings (columns 2-4); rows U = 0, 5, 10.
    nb = numel(ref.slice_beta);
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.75, [60 60 1300 1000]);
    tl = tiledlayout(fig, 3, 1 + nb, 'TileSpacing', 'compact', 'Padding', 'tight');
    cb = [0.10 0.30 0.80];                 % estimate: line and band, every panel
    dec = paper.slice_decades;             % frequency slices: log scale over this many decades
    k = 0; wp = zeros(3, 1);
    ins = {};                              % slice panels that get a peak inset
    for i = 1:3
        d = D{i};
        wp(i) = d.w(d.kp);
        k = k + 1;
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        lo = squeeze(min(d.X(d.kp,:,:), [], 3)); hi = squeeze(max(d.X(d.kp,:,:), [], 3));
        [bm, lo] = local_mirror(d.b, lo(:), paper); [~, hi] = local_mirror(d.b, hi(:), paper);
        [~, xm] = local_mirror(d.b, d.Xmed(d.kp,:).', paper); [~, sm] = local_mirror(d.b, d.St(d.kp,:).', paper);
        fill(ax, [bm; flipud(bm)], [lo; flipud(hi)], cb, ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none', 'DisplayName', 'records, min--max');
        plot(ax, bm, xm, '-', 'Color', cb, 'LineWidth', 1.4, ...
            'DisplayName', 'median record');
        plot(ax, bm, sm, 'k-', 'LineWidth', 1.8, 'DisplayName', 'simulated');
        local_dir_axis(ax, bm, paper);
        if i == 3, xlabel(ax, '$\beta$ [deg]', 'Interpreter', 'latex'); end
        ylabel(ax, '$S(\omega_p,\beta)$', 'Interpreter', 'latex');
        if i == 1
            local_legend(ax, fs, 3);
        end
        local_axes_style(ax, fs);
        if style == "working"
            title(ax, sprintf('$U = %g$ m/s, $\\omega_p = %.2f$ rad/s', ref.U(i), wp(i)), ...
                'Interpreter', 'latex', 'FontSize', fs);
        else
            local_panel_letter(ax, k, fs);
        end
        for q = 1:nb
            k = k + 1;
            [~, jb] = min(abs(d.b - ref.slice_beta(q)));
            ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
            lo = min(d.X(:,jb,:), [], 3); hi = max(d.X(:,jb,:), [], 3);
            top = max([d.St(:,jb); hi]);
            if dec > 0
                fl = top * 10^(-dec);              % clip values below the floor
                cl = @(x) max(x, fl);
            else
                fl = 0; cl = @(x) x;
            end
            fill(ax, [d.w; flipud(d.w)], [cl(lo); flipud(cl(hi))], cb, ...
                'FaceAlpha', 0.25, 'EdgeColor', 'none');
            plot(ax, d.w, cl(d.Xmed(:,jb)), '-', 'Color', cb, 'LineWidth', 1.4);
            plot(ax, d.w, cl(d.St(:,jb)), 'k-', 'LineWidth', 1.8);
            ins(end+1, :) = {ax, d.w, lo, hi, d.Xmed(:,jb), d.St(:,jb)}; %#ok<AGROW>
            xlim(ax, [d.w(1) d.wmax]);
            if dec > 0
                set(ax, 'YScale', 'log'); ylim(ax, [fl, 2 * top]);
                yticks(ax, 10.^(ceil(log10(fl)):floor(log10(2 * top))));
                ax.YMinorGrid = 'off';
            end
            if i == 3, xlabel(ax, '$\omega$ [rad/s]', 'Interpreter', 'latex'); end
            if q == 1, ylabel(ax, '$S(\omega,\beta)$', 'Interpreter', 'latex'); end
            local_axes_style(ax, fs);
            if style == "working"
                title(ax, sprintf('$\\beta = %g^\\circ$', d.b(jb)), 'Interpreter', 'latex', 'FontSize', fs);
            else
                local_panel_letter(ax, k, fs);
            end
        end
    end
    if style == "working"
        title(tl, sprintf(['SBE, $T_p = 9$ s, spread: simulated (black), median record ' ...
            '(line), min--max over %d records (band); per side'], D{1}.n), ...
            'Interpreter', 'latex', 'FontSize', fs);
    end
    % insets: the peak of every frequency slice on a linear scale
    drawnow;
    fp = getpixelposition(fig);
    for i = 1:size(ins, 1)
        [ax, w, lo, hi, md, st] = ins{i,:};
        pp = getpixelposition(ax, true) ./ [fp(3) fp(4) fp(3) fp(4)];
        [pk, kp] = max(st);
        if ~(pk > 0), continue; end
        kk = find(st >= 0.05 * pk);
        wl = [w(max(1, kk(1) - 1)), w(min(numel(w), kk(end) + 1))];
        a2 = axes(fig, 'Position', [pp(1) + 0.56 * pp(3), pp(2) + 0.50 * pp(4), ...
            0.40 * pp(3), 0.44 * pp(4)]);
        hold(a2, 'on'); box(a2, 'on');
        fill(a2, [w; flipud(w)], [lo(:); flipud(hi(:))], cb, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
        plot(a2, w, md, '-', 'Color', cb, 'LineWidth', 1.1);
        plot(a2, w, st, 'k-', 'LineWidth', 1.3);
        xlim(a2, wl); ylim(a2, [0, 1.25 * max([pk; hi(kk)])]);
        set(a2, 'XTick', [], 'YTick', [], 'Color', 'w');
        xline(a2, w(kp), ':', 'Color', [0.4 0.4 0.4]);
    end
    name = 'S4_fig_slices';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        rows = strings(0, 1);
        for i = 1:3
            a = char('a' + (1 + nb)*(i-1));
            z = char('a' + (1 + nb)*(i-1) + nb);
            rows(end+1) = sprintf('(%s)--(%s) $U = %g$~m/s ($\\omega_p = %.2f$~rad/s)', ...
                a, z, ref.U(i), wp(i)); %#ok<AGROW>
        end
        cap = sprintf(['Sections through the SBE estimate, spread sea, $T_p = 9$~s: %s. Column 1: ' ...
            'directional distribution at $\\omega_p$; columns 2--4: frequency spectrum at ' ...
            '$\\beta = %s^\\circ$ (%d decades; insets: the peak, linear). Black: simulated; line: ' ...
            'median record; band: range over %d records. Values per side.'], ...
            strjoin(rows, '; '), join(string(ref.slice_beta(:).'), "^\circ$, $"), ...
            paper.slice_decades, D{1}.n);
        cap = local_rule_text(cap, paper);
        local_write_figure_tex(dirs.paper, name, cap, 'fig:slices_records');
    end
    close(fig);
end

function D = local_sensing_data(C, ref)
    % Sensor positions, and the response per unit wave amplitude of every
    % (folded) heading: sqrt(||A_k(:,j)||), A_k columns = vec(T T^H) * weights.
    id = ref.spread_U(1) + "_r01";
    R = local_load_raw(C, id);
    F = load(char(R.files.forward), 'forward');
    xn = double(F.forward.xn(:));
    sc = R.input.sensor_config;
    D.x_sensor = xn(sc.acc_dofs(:));
    D.x_beam = [min(xn) max(xn)];
    D.L = diff(D.x_beam);
    D.n_sensors = numel(sc.acc_dofs);
    D.sensor_type = "vertical acceleration";
    A = R.inverse.Acell;
    D.w = double(R.inverse.omega_abs(:));
    D.b = double(R.inverse.beta_deg(:));
    D.T = zeros(numel(A), numel(D.b));
    for k = 1:numel(A)
        D.T(k,:) = sqrt(vecnorm(A{k}, 2, 1));
    end
    D.T = D.T / max(D.T(:));
    D.spectra = cell(numel(ref.single_U0), 1); D.Tp = [5 9 15];
    for i = 1:numel(ref.single_U0)
        Ri = local_load_raw(C, ref.single_U0(i) + "_r01");
        D.spectra{i} = struct('w', double(Ri.inverse.omega_abs(:)), ...
            'S', double(Ri.truth.sdir_on_inverse_grid(:, 1)));
    end
end

function D = local_rank_data(C, ref)
    % Singular values of the folded, half-vectorised A_k per frequency line.
    D.grid = cell(numel(ref.grid), 1);
    for i = 1:numel(ref.grid)
        R = local_load_raw(C, ref.grid(i) + "_r01");
        D.grid{i} = local_sv_struct(R.inverse.Acell, R.inverse.omega_abs);
        D.grid{i}.Nb = numel(R.inverse.beta_deg);
        D.grid{i}.Nb_unfolded = numel(R.case.inverse.beta_deg);
        D.grid{i}.Ny = R.dimensions.Ny;
    end
    D.speed = cell(numel(ref.spread_U), 1);
    for i = 1:numel(ref.spread_U)
        R = local_load_raw(C, ref.spread_U(i) + "_r01");
        D.speed{i} = local_sv_struct(R.inverse.Acell, R.inverse.omega_abs);
        D.speed{i}.sp = [];
        try   % true spectrum on the case's own (encounter) lines, for the energy band
            S = sum(double(R.truth.sdir_on_inverse_grid), 2);
            if numel(S) == numel(D.speed{i}.w)
                D.speed{i}.sp = struct('w', D.speed{i}.w, 'S', S);
            end
        catch
        end
    end
    % fewer sensors: keep the cross-spectral entries of a subset of the
    % sensors (evenly spread over the existing ones) of the 5-deg reference
    R = local_load_raw(C, ref.grid(1) + "_r01");
    Ny = R.dimensions.Ny;
    [pi_, pj_] = local_halfvec_pairs(Ny);
    D.sensors = cell(numel(ref.sensor_counts), 1);
    for i = 1:numel(ref.sensor_counts)
        ns = min(ref.sensor_counts(i), Ny);
        keep = unique(round(linspace(1, Ny, ns)));
        rows = ismember(pi_, keep) & ismember(pj_, keep);
        Ak = cellfun(@(A) A(rows, :), R.inverse.Acell, 'UniformOutput', false);
        D.sensors{i} = local_sv_struct(Ak, R.inverse.omega_abs);
        D.sensors{i}.n = ns;
        D.sensors{i}.n_data = sum(rows);
    end
end

function d = local_sv_struct(Acell, omega)
    K = numel(Acell);
    r = min(size(Acell{1}));
    sv = nan(r, K);
    for k = 1:K
        s = svd(Acell{k});
        sv(1:numel(s), k) = s;
    end
    d.w = double(omega(:));
    d.sv = sv;
    d.svn = sv ./ sv(1, :);                 % sigma_i / sigma_1
    d.n_data = size(Acell{1}, 1);
end

function [pi_, pj_] = local_halfvec_pairs(Ny)
    % Sensor pair (i, j) of each row of the half-vectorised system
    % (solvers/hermitian_halfvec_systems.m: diag, Re upper, Im upper).
    [iu, ju] = find(triu(true(Ny), 1));
    pi_ = [(1:Ny).'; iu; iu];
    pj_ = [(1:Ny).'; ju; ju];
end

function r = local_eff_rank(svn, tol)
    r = sum(svn >= tol, 1);
end

function local_fig_setup(D, paper, style, dirs)
    % Set-up seen from above, in the style of the theory sketch: hull with
    % the bow on the left, forward speed V, heading circle with beta measured
    % from following seas (0 deg) through beam seas (90 deg) to head seas
    % (180 deg), and the sensor positions along the hull.
    [fig, fs] = local_new_figure(paper, style, 0.5, 0.78, [60 60 900 700]);
    ax = axes(fig, 'Position', [0.02 0.02 0.96 0.96]); hold(ax, 'on');
    h = 0.27;                                   % hull half-width (drawing units)
    xb = -0.62;                                 % start of the bow
    y = linspace(-h, h, 101);
    bow = xb - (-1 - xb) * -(1 - abs(y) / h) .^ 0.6;
    plot(ax, [bow, 1, 1, bow(1)], [y, h, -h, -h], 'k-', 'LineWidth', 1.6);
    % heading circle and axes
    th = linspace(0, 2 * pi, 361);
    plot(ax, 1.5 * cos(th), 1.5 * sin(th), 'k:', 'LineWidth', 0.6);
    plot(ax, [-1.62 -1.0], [0 0], 'k--', [1.0 1.62], [0 0], 'k--', 'LineWidth', 0.6);
    plot(ax, [0 0], [-1.62 -h], 'k--', [0 0], [h 1.62], 'k--', 'LineWidth', 0.6);
    lab = {[1.68 0], '$0^\circ$', 'left'; [-1.68 0], '$180^\circ$', 'right'; ...
           [0 -1.68], '$90^\circ$', 'center'; [0 1.68], '$270^\circ$', 'center'};
    for i = 1:size(lab, 1)
        va = 'middle'; if lab{i,1}(2) < 0, va = 'top'; elseif lab{i,1}(2) > 0, va = 'bottom'; end
        text(ax, lab{i,1}(1), lab{i,1}(2), lab{i,2}, 'Interpreter', 'latex', 'FontSize', fs, ...
            'HorizontalAlignment', lab{i,3}, 'VerticalAlignment', va);
    end
    % forward speed
    quiver(ax, 0.45, 0.12, -0.9, 0, 0, 'k', 'LineWidth', 1.0, 'MaxHeadSize', 0.12);
    text(ax, 0.52, 0.12, '$V$', 'Interpreter', 'latex', 'FontSize', fs, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    % sensors: beam coordinate x mapped onto the hull (bow on the left)
    s = (D.x_sensor - mean(D.x_beam)) / (D.L / 2);          % -1..1 along the beam
    if paper.bow_at_positive_x, s = -s; end
    s = 0.80 * s + 0.10;                                    % inside the hull outline
    plot(ax, s, -0.07 * ones(size(s)), 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', [0.85 0.33 0.1], ...
        'MarkerEdgeColor', 'k');
    for i = 1:numel(s)
        text(ax, s(i), -0.12, sprintf('%d', i), 'Interpreter', 'latex', 'FontSize', fs - 2, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    end
    % an incoming wave and the heading angle
    b = deg2rad(135);
    p0 = 1.62 * [cos(-b) sin(-b)]; p1 = 0.42 * [cos(-b) sin(-b)];
    quiver(ax, p0(1), p0(2), p1(1) - p0(1), p1(2) - p0(2), 0, 'k', 'LineWidth', 0.9, ...
        'MaxHeadSize', 0.12);
    ta = linspace(0, -b, 120); ra = 1.15;
    plot(ax, ra * cos(ta), ra * sin(ta), 'k-', 'LineWidth', 0.8);
    te = ta(end); tg = [sin(te) -cos(te)] * 0.12;          % tangent, clockwise
    quiver(ax, ra * cos(te) - tg(1), ra * sin(te) - tg(2), tg(1), tg(2), 0, 'k', ...
        'LineWidth', 0.8, 'MaxHeadSize', 1.5);
    text(ax, 0.92 * cos(-b * 0.55), 0.92 * sin(-b * 0.55), '$\beta$', 'Interpreter', 'latex', ...
        'FontSize', fs + 1, 'HorizontalAlignment', 'center');
    axis(ax, 'equal'); axis(ax, 'off');
    xlim(ax, [-2.05 2.05]); ylim(ax, [-1.85 1.85]);
    name = 'S1_fig_setup';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        cap = sprintf(['Set-up seen from above. The %.0f~m beam moves with forward speed $V$ (bow ' ...
            'on the left); %d %s sensors ($\\bullet$, numbered) are spread along it. The wave ' ...
            'heading $\\beta$ is measured from following seas ($0^\\circ$) through beam seas ' ...
            '($90^\\circ$) to head seas ($180^\\circ$); headings $180$--$360^\\circ$ mirror ' ...
            '$0$--$180^\\circ$ for the vertical response and are folded onto them.'], ...
            D.L, D.n_sensors, D.sensor_type);
        local_write_figure_tex(dirs.paper, name, cap, 'fig:setup', 0.5);
    end
    close(fig);
end

function local_fig0(D, paper, style, dirs)
    % (a) wave spectra; (b) response per unit wave over frequency and heading.
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.52, [60 60 1200 700]);
    tl = tiledlayout(fig, 4, 1, 'TileSpacing', 'compact', 'Padding', 'tight');
    xr = [D.w(1) min(D.w(end), 3.5)];
    % (a) wave spectra
    ax = nexttile(tl, 1); hold(ax, 'on'); box(ax, 'on');
    % behind the spectra: the largest response over heading at each frequency
    % (linear, relative to its maximum), so that the overlap of wave energy
    % and response can be seen
    rmax = max(D.T, [], 2); rmax = rmax / max(rmax);
    area(ax, D.w, rmax, 'FaceColor', [0.85 0.85 0.85], 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');
    ls = {'-', '--', ':'};
    for i = 1:numel(D.spectra)
        sp = D.spectra{i};
        plot(ax, sp.w, sp.S / max(sp.S), ls{i}, 'Color', 'k', 'LineWidth', 1.1);
        [~, kp] = max(sp.S);
        % label to the right of the peak, clear of the panel letter
        text(ax, sp.w(kp) + 0.04, 1.0, sprintf('%g s', D.Tp(i)), 'Interpreter', 'latex', ...
            'FontSize', fs - 1, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    end
    xlim(ax, xr); ylim(ax, [0 1.75]); yticks(ax, [0 0.5 1]); set(ax, 'XTickLabel', []);
    ylabel(ax, '$S/S_{\max}$', 'Interpreter', 'latex');
    local_axes_style(ax, fs);
    local_label(ax, 1, style, fs, 'Wave spectra (normalised)');
    % (b) response map
    ax = nexttile(tl, 2, [3 1]); hold(ax, 'on'); box(ax, 'on');
    imagesc(ax, D.w, D.b, log10(max(D.T, 1e-5)).'); axis(ax, 'xy');
    colormap(ax, parula); caxis(ax, [-4 0]);
    cb = colorbar(ax, 'eastoutside'); cb.TickLabelInterpreter = 'latex';
    cb.Label.String = '$\log_{10}$ response (rel.)'; cb.Label.Interpreter = 'latex';
    cb.FontSize = fs;
    for i = 1:numel(D.Tp)
        xline(ax, 2 * pi / D.Tp(i), 'k:', 'LineWidth', 0.9);
    end
    xlim(ax, xr); ylim(ax, [min(D.b) 180]);
    yticks(ax, 90:15:180);
    xlabel(ax, '$\omega$ [rad/s]', 'Interpreter', 'latex');
    ylabel(ax, '$\beta$ [$^\circ$]', 'Interpreter', 'latex');
    local_axes_style(ax, fs);
    local_label(ax, 2, style, fs, 'Response per unit wave amplitude; dotted: spectral peaks');
    name = 'S1_fig_response';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        cap = sprintf(['(a) Normalised wave spectra, $T_p = 5$, 9 and 15~s; grey: the largest ' ...
            'response over heading (linear). (b) Sensor response per unit wave amplitude against ' ...
            '$\\omega$ and $\\beta$ ($U = 0$), relative to its maximum, over four decades. ' ...
            'Dotted: spectral peaks.']);
        local_write_figure_tex(dirs.paper, name, cap, 'fig:sensing_physics');
    end
    close(fig);
end

function local_fig_sensing(D0, D, ref, paper, style, dirs)
    % REVISION 22: (a) normalised wave spectra with the largest response over
    % heading; (b) response per unit wave over frequency and heading; (c)
    % normalised singular values of A_k with the relative sampling error.
    % One frequency axis for all panels; one colour bar for the layout.
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.90, [60 60 1200 1150]);   % FIX 23: taller (c)
    % FIX 23: a 6 x 22 grid; the axes span 20 columns, the colour bar sits in
    % column 21 beside (b) only, column 22 leaves room for its labels.
    nc_ = 22; na_ = 20;
    tl = tiledlayout(fig, 7, nc_, 'TileSpacing', 'compact', 'Padding', 'tight');
    g1 = D.grid{1};
    xr = [D0.w(1) min(D0.w(end), 3.5)];
    % (a) wave spectra and largest response
    ax = nexttile(tl, 1, [1 na_]); hold(ax, 'on'); box(ax, 'on');
    rmax = max(D0.T, [], 2); rmax = rmax / max(rmax);
    area(ax, D0.w, rmax, 'FaceColor', [0.85 0.85 0.85], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    lsp = {'-', '--', ':'};
    for i = 1:numel(D0.spectra)
        sp = D0.spectra{i};
        plot(ax, sp.w, sp.S / max(sp.S), lsp{i}, 'Color', 'k', 'LineWidth', 1.1);
    end   % FIX 23: no text in the panel; line styles are given in the caption
    xlim(ax, xr); ylim(ax, [0 1.15]); yticks(ax, [0 0.5 1]); set(ax, 'XTickLabel', []);
    ylabel(ax, '$S/S_{\max}$', 'Interpreter', 'latex');
    local_axes_style(ax, fs); local_label(ax, 1, style, fs, 'Wave spectra (normalised)');
    % (b) response map
    ax = nexttile(tl, nc_ + 1, [3 na_]); hold(ax, 'on'); box(ax, 'on');
    imagesc(ax, D0.w, D0.b, log10(max(D0.T, 1e-5)).'); axis(ax, 'xy');
    colormap(ax, parula); caxis(ax, [-4 0]);
    cb = colorbar(ax); cb.Layout.Tile = 2 * nc_ - 1; cb.Layout.TileSpan = [3 1];   % beside (b) only
    cb.TickLabelInterpreter = 'latex';
    cb.Label.String = '$\log_{10}$ response (rel.)'; cb.Label.Interpreter = 'latex'; cb.FontSize = fs;
    for i = 1:numel(D0.Tp), xline(ax, 2 * pi / D0.Tp(i), 'k:', 'LineWidth', 0.9); end
    xlim(ax, xr); ylim(ax, [min(D0.b) 180]); yticks(ax, 90:30:180); set(ax, 'XTickLabel', []);
    ylabel(ax, '$\beta$ [$^\circ$]', 'Interpreter', 'latex');
    local_axes_style(ax, fs); local_label(ax, 2, style, fs, 'Response per unit wave amplitude');
    % (c) singular values
    ax = nexttile(tl, 4 * nc_ + 1, [3 na_]); hold(ax, 'on'); box(ax, 'on');
    tol = 1 ./ sqrt(ref.noise_segments);
    sp = []; if numel(D0.spectra) >= 2, sp = D0.spectra{2}; end   % Tp = 9 s
    local_shade_band(ax, sp, [1e-4 1]);
    ni = size(g1.svn, 1); nc = min(6, ni);
    for i = nc + 1:ni
        plot(ax, g1.w, g1.svn(i, :), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.6, 'HandleVisibility', 'off');
    end
    plot(ax, xr, [1 1], '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.3, 'DisplayName', '$i = 1$');
    ci = lines(nc - 1);
    for i = 2:nc
        plot(ax, g1.w, g1.svn(i, :), '-', 'Color', ci(i - 1, :), 'LineWidth', 1.3, 'DisplayName', sprintf('$i = %d$', i));
    end
    lsn = {'--', '-.'};
    for t = 1:numel(tol)
        plot(ax, xr, tol(t) * [1 1], lsn{t}, 'Color', 'k', 'LineWidth', 1.0, ...
            'DisplayName', sprintf('$1/\\sqrt{%d}$', ref.noise_segments(t)));
    end
    local_legend(ax, fs, 4, 'south');   % FIX 23: legend below (c), the panel it belongs to
    set(ax, 'YScale', 'log'); ylim(ax, [1e-4 2]); xlim(ax, xr); ax.YMinorGrid = 'off';
    yticks(ax, 10.^(-4:0));
    yticklabels(ax, arrayfun(@(e) sprintf('$10^{%d}$', e), -4:0, 'UniformOutput', false));
    xlabel(ax, '$\omega$ [rad/s]', 'Interpreter', 'latex');
    ylabel(ax, '$\sigma_i/\sigma_1$', 'Interpreter', 'latex');
    local_axes_style(ax, fs); local_label(ax, 3, style, fs, 'Singular values');
    % effective ranks in the energy band -> table_rank
    T = local_rank_table(D, ref, sp, tol(1));
    if style == "paper"
        writetable(T, fullfile(dirs.table, 'S1_table_rank.csv'));
        local_write_rank_tex(T, ref, fullfile(dirs.table, 'S1_table_rank.tex'));
    end
    name = 'S1_fig_response';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        rg = T.EffRank(T.Group == "heading grid");
        cap = sprintf(['Sensitivity and directional information of the measured responses ($U = 0$). ' ...
            '(a) Normalised wave spectra, $T_p = 5$~s (solid), 9~s (dashed) and 15~s (dotted); grey: the ' ...
            'largest value over heading of the quantity in (b), normalised to 1 (linear scale). (b) ' ...
            'Response per unit wave amplitude, $\\|\\tilde{\\mathbf{a}}_{k,j}\\|_2^{1/2}$ with ' ...
            '$\\tilde{\\mathbf{a}}_{k,j}$ the column of $\\tilde{\\mathbf{A}}_k$ for heading $\\beta_j$, ' ...
            'relative to its maximum, over four decades; dotted: spectral peaks. (c) ' ...
            'Normalised singular values $\\sigma_i/\\sigma_1$ of $\\tilde{\\mathbf{A}}_k$ ($N_y = %d$ ' ...
            'sensors, %d data, $N_\\beta = %d$ headings on a %d$^\\circ$ grid; $i = 2,\\ldots,6$ in ' ...
            'colour); dashed and dash-dotted: relative sampling error $1/\\sqrt{N}$ with $N \\approx N_s = %d$ ' ...
            'and %d, a heuristic indicator of the resolvable patterns rather than a strict limit; shaded: ' ...
            'energy band of the $T_p = 9$~s sea (lines where its spectrum exceeds 5\\,\\%% of the peak), ' ...
            'where about %s patterns lie above the threshold.'], ...
            g1.Ny, g1.n_data, g1.Nb, ref.grid_deg(1), ref.noise_segments(1), ref.noise_segments(2), ...
            sprintf('%g', rg(1)));
        local_write_figure_tex(dirs.paper, name, cap, 'fig:sensing_physics');
    end
    close(fig);
end

function local_fig4(D, D0, ref, paper, style, dirs)
    % How many directional quantities the data determine per frequency
    % (reviewer R2.3): sigma_i/sigma_1 of A_k against omega with the data
    % noise level. The effective ranks go to table_rank (written here).
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.45, [60 60 1300 560]);
    ax = axes(fig); hold(ax, 'on'); box(ax, 'on');
    g1 = D.grid{1};
    xr = [g1.w(1) min(g1.w(end), 3.5)];
    tol = 1 ./ sqrt(ref.noise_segments);       % relative sampling error of the data
    sp = []; if ~isempty(D0) && numel(D0.spectra) >= 2, sp = D0.spectra{2}; end   % Tp = 9 s
    local_shade_band(ax, sp, [1e-4 1]);
    ni = size(g1.svn, 1); nc = min(6, ni);
    for i = nc + 1:ni
        plot(ax, g1.w, g1.svn(i, :), '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.6, ...
            'HandleVisibility', 'off');
    end
    plot(ax, xr, [1 1], '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.3, ...
        'DisplayName', '$i = 1$ (reference)');
    ci = lines(nc - 1);
    for i = 2:nc
        plot(ax, g1.w, g1.svn(i, :), '-', 'Color', ci(i - 1, :), 'LineWidth', 1.3, ...
            'DisplayName', sprintf('$i = %d$', i));
    end
    lsn = {'--', '-.'};
    for t = 1:numel(tol)
        plot(ax, xr, tol(t) * [1 1], lsn{t}, 'Color', 'k', 'LineWidth', 1.0, ...
            'DisplayName', sprintf('noise, %d segments', ref.noise_segments(t)));
    end
    local_legend(ax, fs, 4);
    set(ax, 'YScale', 'log'); ylim(ax, [1e-4 2]); xlim(ax, xr);
    ax.YMinorGrid = 'off';
    xlabel(ax, '$\omega$ [rad/s]', 'Interpreter', 'latex');
    ylabel(ax, '$\sigma_i/\sigma_1$', 'Interpreter', 'latex');
    local_axes_style(ax, fs);
    if style == "working"
        title(ax, sprintf(['$\\sigma_i/\\sigma_1$ ($i > %d$ grey), %d$^\\circ$ grid, $U = 0$; ' ...
            'shaded: $T_p = 9$ s energy band'], nc, ref.grid_deg(1)), 'Interpreter', 'latex', ...
            'FontSize', fs);
    end
    % effective ranks in the energy band -> table_rank
    T = local_rank_table(D, ref, sp, tol(1));
    if style == "paper"
        writetable(T, fullfile(dirs.table, 'S1_table_rank.csv'));
        local_write_rank_tex(T, ref, fullfile(dirs.table, 'S1_table_rank.tex'));
        disp(T);
    end
    name = 'S1_fig_rank';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        rg = T.EffRank(T.Group == "heading grid");
        cap = sprintf(['Normalised singular values $\\sigma_i/\\sigma_1$ of $\\tilde{\\mathbf{A}}_k$ ' ...
            '($N_y = %d$ sensors, %d data, $N_\\beta = %d$ headings on a %d$^\\circ$ grid, ' ...
            '$U = 0$; $i = 2,\\ldots,6$ in colour). Dashed: relative sampling error ' ...
            '$1/\\sqrt{N_s}$ for $N_s = %d$ and %d. Shaded: energy band of the $T_p = 9$~s sea, ' ...
            'where about %s patterns lie above it.'], D.grid{1}.Ny, ...
            D.grid{1}.n_data, D.grid{1}.Nb, ref.grid_deg(1), ref.noise_segments(1), ...
            ref.noise_segments(2), sprintf('%g', rg(1)));
        local_write_figure_tex(dirs.paper, name, cap, 'fig:rank');
    end
    close(fig);
end

function T = local_rank_table(D, ref, sp, tol)
    % Median effective rank (sigma_i/sigma_1 >= tol) over the lines in the
    % energy band, for the heading grids, sensor subsets and speeds.
    Group = strings(0, 1); Setting = strings(0, 1); Unknowns = zeros(0, 1);
    Data = zeros(0, 1); EffRank = zeros(0, 1);
    for i = 1:numel(D.grid)
        g = D.grid{i}; k = local_band(g.w, sp);
        Group(end+1, 1) = "heading grid"; Setting(end+1, 1) = sprintf('%d deg', ref.grid_deg(i));
        Unknowns(end+1, 1) = g.Nb; Data(end+1, 1) = g.n_data;
        EffRank(end+1, 1) = median(local_eff_rank(g.svn(:, k), tol));
    end
    for i = 1:numel(D.sensors)
        s = D.sensors{i}; k = local_band(s.w, sp);
        Group(end+1, 1) = "sensors"; Setting(end+1, 1) = sprintf('%d', s.n);
        Unknowns(end+1, 1) = D.grid{1}.Nb; Data(end+1, 1) = s.n_data;
        EffRank(end+1, 1) = median(local_eff_rank(s.svn(:, k), tol));
    end
    for i = 1:numel(D.speed)
        s = D.speed{i}; k = local_band(s.w, s.sp);
        Group(end+1, 1) = "forward speed"; Setting(end+1, 1) = sprintf('%g m/s', ref.U(i));
        Unknowns(end+1, 1) = D.grid{1}.Nb; Data(end+1, 1) = s.n_data;
        EffRank(end+1, 1) = median(local_eff_rank(s.svn(:, k), tol));
    end
    T = table(Group, Setting, Unknowns, Data, EffRank);
end

function local_write_rank_tex(T, ref, file)
    fid = fopen(file, 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_05_build_manuscript_outputs.m\n');
    fprintf(fid, ['%% Median effective rank: number of sigma_i/sigma_1 >= 1/sqrt(%d), over the ' ...
        'frequency lines in the energy band (S > 5%% of peak) of the Tp = 9 s spread sea.\n'], ...
        ref.noise_segments(1));
    fprintf(fid, '\\begin{tabular}{llrrr}\n\\toprule\n');
    fprintf(fid, ' & & unknowns & data & effective rank \\\\\n\\midrule\n');
    grp = unique(T.Group, 'stable');
    for g = 1:numel(grp)
        Tg = T(T.Group == grp(g), :);
        for i = 1:height(Tg)
            lab = ""; if i == 1, lab = grp(g); end
            fprintf(fid, '%s & %s & %d & %d & %g \\\\\n', lab, ...
                replace(replace(Tg.Setting(i), " deg", "$^\circ$"), " m/s", "~m/s"), ...
                Tg.Unknowns(i), Tg.Data(i), Tg.EffRank(i));
        end
        if g < numel(grp), fprintf(fid, '\\midrule\n'); end
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
end

function k = local_band(w, sp)
    % Lines inside the energy band of a spectrum (S > 5% of its peak).
    if isempty(sp)
        k = true(size(w(:).')); return
    end
    S = interp1(sp.w, sp.S / max(sp.S), w(:).', 'linear', 0);
    k = S > 0.05;
    if ~any(k), k = true(size(k)); end
end

function local_shade_band(ax, sp, yl)
    % Light vertical band over the energy range of a spectrum (S > 5% of its peak).
    if isempty(sp), return; end
    k = sp.S / max(sp.S) > 0.05;
    w = [min(sp.w(k)) max(sp.w(k))];
    h = patch(ax, w([1 2 2 1]), yl([1 1 2 2]), [0.92 0.92 0.92], 'EdgeColor', 'none', ...
        'HandleVisibility', 'off');
    uistack(h, 'bottom');
end

function s = local_list(x)
    % "a, b and c" with compact numbers.
    p = arrayfun(@(v) sprintf('%g', round(10 * v) / 10), x(:).', 'UniformOutput', false);
    if numel(p) == 1
        s = p{1};
    else
        s = [strjoin(p(1:end-1), ', ') ' and ' p{end}];
    end
end

function D = local_model_error_data(C, paper, repo_root, tag)
    % Error against the size of the error in the inverse model, per parameter
    % (median, min, max over the records), and the frequency spectra of the
    % median records at +-10 % (SBE AR(2)).
    T = C(contains(C.StudyTags, tag) & ismember(C.Solver, paper.sbe) & ...
        C.SelectionMode == paper.mode, :);
    if isempty(T), error('No %s cases in the catalog.', tag); end
    D.Tp = T.Tp(1); D.U = T.U(1);
    D.suffix = '';                                   % T_p = 9 s: the main figure names
    if D.Tp ~= 9, D.suffix = sprintf('_Tp%02d', round(D.Tp)); end
    par = strings(height(T), 1); lev = zeros(height(T), 1);
    for i = 1:height(T)
        tok = regexp(char(T.BaseID(i)), '_(Ma|Ch|EI)([mp])(\d+)_', 'tokens', 'once');
        if isempty(tok), par(i) = "none"; lev(i) = 0; continue; end
        par(i) = tok{1}; lev(i) = str2double(tok{3}) * (1 - 2 * (tok{2} == 'm'));
    end
    T.Par = par; T.Lev = lev;
    D.pars = ["Ma", "Ch", "EI"];
    D.names = ["added mass", "hydrodynamic damping", "flexural stiffness"];
    for s = 1:numel(paper.sbe)
        for p = 1:numel(D.pars)
            Tp = T(T.Solver == paper.sbe(s) & (T.Par == D.pars(p) | T.Par == "none"), :);
            L = unique(Tp.Lev).';
            st = nan(3, numel(L)); sb = nan(3, numel(L));
            for j = 1:numel(L)
                e = Tp.SpectrumRelError(Tp.Lev == L(j));
                st(:, j) = [median(e); min(e); max(e)];
                bh = Tp.HsEstimate(Tp.Lev == L(j)) ./ Tp.HsTrue(Tp.Lev == L(j)) - 1;
                sb(:, j) = 100 * [median(bh); min(bh); max(bh)];   % signed Hs bias [%]
            end
            D.lev{s, p} = L; D.err{s, p} = st; D.bias{s, p} = sb;
        end
    end
    % spectra at +-10 %, SBE AR(2): the same record for every model (the
    % median record of the nominal model), so only the inverse model differs
    nm = paper.sbe(end);
    D.spec = {};
    bases = unique(T.BaseID(T.Solver == nm & (abs(T.Lev) == 10 | T.Par == "none")));
    [~, r0] = local_median_record(C, unique(T.BaseID(T.Par == "none")), nm, paper.mode);
    D.r = r0;
    for i = 1:numel(bases)
        id = bases(i) + sprintf("_r%02d", r0);
        L = load(char(C.ResultFile(find(C.CaseID == id, 1))), 'result'); R = L.result;
        b = double(R.inverse.beta_deg(:)).';
        w = local_beta_weights(deg2rad(b));
        k = find(T.BaseID == bases(i), 1);
        sp = struct('par', T.Par(k), 'lev', T.Lev(k), 'w', double(R.inverse.omega_abs(:)), ...
            'S1', local_spectrum(R, nm, paper.mode) * w(:), ...
            'S1t', double(R.truth.sdir_on_inverse_grid) * w(:));
        D.spec{end+1} = sp;
    end
    D.n = numel(unique(T.CaseID(T.Par == "none")));
    [D.wn, D.wn_name] = local_wet_bending(repo_root);
end

function [wn, names] = local_wet_bending(repo_root)
    % Wet natural frequencies of the bending modes (Script 11), if available.
    wn = []; names = strings(0, 1);
    f = fullfile(repo_root, 'data', '01_beam_model', 'data_beam_model_11_natural_frequencies.mat');
    if ~isfile(f)
        warning('Script 11 output not found: no natural frequencies marked.'); return
    end
    L = load(f, 'nf'); NT = L.nf.table;
    k = contains(string(NT.Name), "bending") & isfinite(NT.Wet);
    wn = NT.Wet(k); names = string(NT.Name(k));
end

function local_fig_model_error(Dl, paper, style, dirs)
    % One row per sea state (T_p = 9 s, then 5 s): (a, b) spectrum error
    % against the error in the inverse model, one line per parameter, SBE
    % AR(1) and AR(2); (c) signed bias of Hs, SBE AR(2).
    nr = numel(Dl);
    ns = numel(paper.sbe); nc = ns + 1;            % REVISION 20: error per SBE, then Hs bias
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.33 * nr + 0.04, [60 60 1300 440 * nr]);
    tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'tight');
    col = local_model_error_colours();
    mk = {'o', 's', '^'};
    lsp = {'-', '--', '-.'};   % FIX 23: line style as well as colour per parameter
    bmin = -1; bmax = 0;      % FIX 23: same H_s axis in all rows
    for r = 1:nr
        for p = 1:numel(Dl{r}.pars)
            B = Dl{r}.bias{numel(paper.sbe), p};
            bmin = min(bmin, min(B(2,:))); bmax = max(bmax, max(B(3,:)));
        end
    end
    pr = ["SBE AR(1)", "SBE AR(2)"]; pr = pr(1:ns);
    ymax = 0;                                       % same error axis in all rows
    for r = 1:nr
        for s = 1:ns
            for p = 1:numel(Dl{r}.pars), ymax = max(ymax, max(Dl{r}.err{s,p}(3,:))); end
        end
    end
    rows = strings(nr, 1);
    for r = 1:nr
        D = Dl{r};
        for s = 1:ns
            ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
            for p = 1:numel(D.pars)
                L = D.lev{s,p}; E = D.err{s,p};
                fill(ax, [L, fliplr(L)], [E(2,:), fliplr(E(3,:))], col(p,:), 'FaceAlpha', 0.12, ...
                    'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(ax, L, E(1,:), [lsp{p} mk{p}], 'Color', col(p,:), 'LineWidth', 1.3, ...
                    'MarkerFaceColor', col(p,:), 'MarkerSize', 4, 'DisplayName', D.names(p));
            end
            xline(ax, 0, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
            xlim(ax, [-11 11]); xticks(ax, -10:5:10); ylim(ax, [0, 1.2 * ymax]);
            if r == nr, xlabel(ax, 'model error [\%]', 'Interpreter', 'latex'); end   % REVISION 19: shorter, not clipped
            if s == 1, ylabel(ax, '$\varepsilon_S$', 'Interpreter', 'latex'); end
            local_axes_style(ax, fs);
            local_label(ax, nc*(r-1) + s, style, fs, sprintf('%s, $T_p = %g$ s', pr(s), D.Tp));
            if r == 1 && s == 1, local_legend(ax, fs, 3, 'north'); end
        end
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        s = numel(pr);
        for p = 1:numel(D.pars)
            L = D.lev{s,p}; B = D.bias{s,p};
            fill(ax, [L, fliplr(L)], [B(2,:), fliplr(B(3,:))], col(p,:), 'FaceAlpha', 0.12, ...
                'EdgeColor', 'none', 'HandleVisibility', 'off');
            plot(ax, L, B(1,:), [lsp{p} mk{p}], 'Color', col(p,:), 'LineWidth', 1.3, ...
                'MarkerFaceColor', col(p,:), 'MarkerSize', 4, 'HandleVisibility', 'off');
        end
        yline(ax, 0, 'k-', 'LineWidth', 0.8, 'HandleVisibility', 'off');
        xline(ax, 0, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
        xlim(ax, [-11 11]); xticks(ax, -10:5:10);
        ylim(ax, [bmin, bmax] + 0.08 * (bmax - bmin) * [-1 1]);
        if r == nr, xlabel(ax, 'model error [\%]', 'Interpreter', 'latex'); end   % REVISION 19: shorter, not clipped
        ylabel(ax, '$H_{s,\mathrm{est}}/H_{s} - 1$ [\%]', 'Interpreter', 'latex');
        local_axes_style(ax, fs);
        local_label(ax, nc*r, style, fs, sprintf('signed $H_s$ bias, $T_p = %g$ s', D.Tp));
        rows(r) = sprintf('(%s)--(%s) $T_p = %g$~s', char('a' + nc*(r-1)), char('a' + nc*r - 1), D.Tp);
    end
    name = 'S5_fig_model_error';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        cap = sprintf(['SBE error against a model error in the inverse model (spread sea, ' ...
            '$U = 0$): %s. The added mass, damping or flexural stiffness of the inverse model is ' ...
            'changed by $-10$ to $+10\\,\\%%$, one at a time; the data use the nominal model. Left: ' ...
            '$\\varepsilon_S$; right: signed error of $H_s$, $100\\,(H_{s,\\mathrm{est}}/H_s - 1)$, ' ...
            'with zero as a solid line; median (line) and range (band) over %d records; added mass ' ...
            '(circles, solid), damping (squares, dashed), stiffness (triangles, dash-dotted). The ' ...
            'same vertical scales are used in both rows.'], strjoin(rows, '; '), Dl{1}.n);
        cap = local_rule_text(cap, paper);
        local_write_figure_tex(dirs.paper, name, cap, 'fig:model_error');
    end
    close(fig);
    local_fig_model_error_spectra(Dl, paper, style, dirs);
end

function local_mark_modes(ax, wn, names, xl, fs, labels)
    % Dotted vertical lines at the wet bending frequencies within the x range.
    yl = ylim(ax);
    for j = 1:numel(wn)
        if wn(j) < xl(1) || wn(j) > xl(2), continue; end
        xline(ax, wn(j), ':', 'Color', [0.35 0.35 0.35], 'LineWidth', 0.9, 'HandleVisibility', 'off');
        if labels
            if strcmp(ax.YScale, 'log'), y = yl(1) * (yl(2) / yl(1))^0.97; else, y = yl(1) + 0.97 * diff(yl); end
            text(ax, wn(j), y, sprintf('%s ', names(j)), 'Rotation', 90, ...
                'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', ...
                'FontSize', fs - 2, 'Interpreter', 'latex', 'Color', [0.35 0.35 0.35]);
        end
    end
end

function col = local_model_error_colours()
    col = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19];   % added mass, damping, stiffness
end

function local_fig_model_error_spectra(Dl, paper, style, dirs)
    % One row per sea state: (left) frequency spectrum with the parameter
    % whose +-10 % error changes eps_S most, against the nominal estimate and
    % the simulated spectrum (log scale); (right) every +-10 % estimate
    % divided by the nominal estimate. Same record for all models in a row.
    nr = numel(Dl);
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.36 * nr + 0.06, [60 60 1300 520 * nr]);
    tl = tiledlayout(fig, nr, 2, 'TileSpacing', 'compact', 'Padding', 'tight');
    col = local_model_error_colours();
    grey = [0.6 0.6 0.6];
    rows = strings(nr, 1); h = gobjects(0, 1); ax1 = [];
    ax2s = gobjects(nr, 1); rall = 0;           % REVISION 19: same vertical scale in (b), (d)
    % REVISION 19: one frequency axis for all rows: the union of the bands
    % where each simulated spectrum exceeds 5 % of its peak
    xl = [Inf, -Inf];
    for r = 1:nr
        s0 = Dl{r}.spec{find(cellfun(@(x) x.par == "none", Dl{r}.spec), 1)};
        kr = find(s0.S1t > 5e-2 * max(s0.S1t)); dw = s0.w(2) - s0.w(1);
        xl = [min(xl(1), s0.w(kr(1)) - 2 * dw), max(xl(2), s0.w(kr(end)) + 2 * dw)];
    end
    for r = 1:nr
        D = Dl{r};
        sp0 = D.spec{find(cellfun(@(x) x.par == "none", D.spec), 1)};
        top = max(sp0.S1t); fl = top * 10^(-paper.slice_decades);
        cut = @(x) local_nan_below(x, fl);
        kr = find(sp0.S1t > 5e-2 * top);
        % REVISION 21: parameter whose +-10 % error changes the SPECTRUM most
        % (largest |S - S_nominal| / max S_nominal in the band, as in the
        % right panel); the eps_S criterion picked damping at Tp = 5 s, whose
        % estimates lie on top of the nominal one
        kb = sp0.w >= xl(1) & sp0.w <= xl(2); pkn = max(sp0.S1);
        dchg = zeros(numel(D.pars), 1);
        for i = 1:numel(D.spec)
            x = D.spec{i}; if x.par == "none", continue; end
            p = find(D.pars == x.par, 1);
            dchg(p) = max(dchg(p), max(abs(x.S1(kb) - sp0.S1(kb))) / pkn);
        end
        [~, pk] = max(dchg);
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        hs = plot(ax, sp0.w, cut(sp0.S1t), 'k-', 'LineWidth', 1.8, 'DisplayName', 'simulated');
        hn = plot(ax, sp0.w, cut(sp0.S1), '-', 'Color', grey, 'LineWidth', 2.2, 'DisplayName', 'nominal model');
        for i = 1:numel(D.spec)
            x = D.spec{i};
            if x.par ~= D.pars(pk), continue; end
            ls = '-'; if x.lev < 0, ls = '--'; end
            plot(ax, x.w, cut(x.S1), ls, 'Color', col(pk,:), 'LineWidth', 1.2, 'HandleVisibility', 'off');
        end
        yla = [fl, 3 * top];                     % REVISION 19: common axis, 2 decades
        set(ax, 'YScale', 'log'); ylim(ax, yla); local_log_ticks(ax, yla);
        xlim(ax, xl);
        local_mark_modes(ax, D.wn, D.wn_name, xl, fs, false);
        if r == nr, xlabel(ax, '$\omega$ [rad/s]', 'Interpreter', 'latex'); end
        ylabel(ax, '$S(\omega)$', 'Interpreter', 'latex');
        local_axes_style(ax, fs);
        local_label(ax, 2*r - 1, style, fs, sprintf('%s $\\pm 10$\\,\\%%, $T_p = %g$ s', D.names(pk), D.Tp));
        if r == 1, ax1 = ax; h = [hs; hn]; end
        ax2 = nexttile(tl); hold(ax2, 'on'); grid(ax2, 'on'); box(ax2, 'on');
        % REVISION 19: difference from the nominal estimate, divided by the
        % peak of the nominal estimate (finite everywhere, unlike a ratio)
        k = sp0.w >= xl(1) & sp0.w <= xl(2);
        pk0 = max(sp0.S1);
        yline(ax2, 0, '-', 'Color', grey, 'LineWidth', 2.2, 'HandleVisibility', 'off');
        rmax = 0;
        for i = 1:numel(D.spec)
            x = D.spec{i};
            if x.par == "none", continue; end
            p = find(D.pars == x.par, 1);
            ls = '-'; if x.lev < 0, ls = '--'; end
            rr = nan(size(sp0.w)); rr(k) = (x.S1(k) - sp0.S1(k)) / pk0;
            rmax = max(rmax, max(abs(rr(k))));
            plot(ax2, sp0.w, rr, ls, 'Color', col(p,:), 'LineWidth', 1.2, 'HandleVisibility', 'off');
        end
        xlim(ax2, xl);
        ax2s(r) = ax2; rall = max(rall, rmax);
        local_mark_modes(ax2, D.wn, D.wn_name, xl, fs, false);
        if r == nr, xlabel(ax2, '$\omega$ [rad/s]', 'Interpreter', 'latex'); end
        ylabel(ax2, '$(\hat S - \hat S_{\mathrm{nominal}}) / \max \hat S_{\mathrm{nominal}}$', 'Interpreter', 'latex');
        local_axes_style(ax2, fs);
        local_label(ax2, 2*r, style, fs, sprintf('change from the nominal estimate, $T_p = %g$ s', D.Tp));
        rows(r) = sprintf(['(%s, %s) $T_p = %g$~s, record %d of %d (the median record of the ' ...
            'nominal model), %s in (%s)'], char('a' + 2*r - 2), char('a' + 2*r - 1), D.Tp, D.r, ...
            D.n, D.names(pk), char('a' + 2*r - 2));
    end
    for r = 1:nr, ylim(ax2s(r), 1.1 * max(rall, 1e-3) * [-1 1]); end
    for p = 1:numel(Dl{1}.pars)
        h(end+1) = plot(ax1, NaN, NaN, '-', 'Color', col(p,:), 'LineWidth', 1.2, ...
            'DisplayName', Dl{1}.names(p)); %#ok<AGROW>
    end
    h(end+1) = plot(ax1, NaN, NaN, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2, 'DisplayName', '$+10\,\%$');
    h(end+1) = plot(ax1, NaN, NaN, '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2, 'DisplayName', '$-10\,\%$');
    lg = legend(ax1, h, 'Interpreter', 'latex', 'Orientation', 'horizontal', 'Box', 'off');
    lg.NumColumns = min(numel(h), 4); lg.FontSize = fs; lg.Layout.Tile = 'south';   % REVISION 19: two rows, not clipped
    name = 'S5_fig_model_error_spectra';
    local_save(fig, name, style, paper, dirs);
    % the dotted lines, named in the caption
    D1 = Dl{1};
    mk = strjoin(arrayfun(@(j) sprintf('%s at %.2f~rad/s', D1.wn_name(j), D1.wn(j)), ...
        1:numel(D1.wn), 'UniformOutput', false), ', ');
    if style == "paper"
        cap = sprintf(['Effect of a $\\pm 10\\,\\%%$ error in the inverse model on the SBE ' ...
            'frequency spectrum (spread sea, $U = 0$; same record for every model in a row): %s. ' ...
            'Left: simulated (black), correct model (grey), and the parameter that changes the ' ...
            'spectrum most, $+10\\,\\%%$ (solid) and $-10\\,\\%%$ (dashed); %d decades. Right: each ' ...
            '$\\pm 10\\,\\%%$ estimate minus the correct-model estimate, divided by its peak. ' ...
            'Dotted: wet bending frequencies, %s.'], ...
            strjoin(rows, '; '), paper.slice_decades, mk);
        cap = local_rule_text(cap, paper);
        local_write_figure_tex(dirs.paper, name, cap, 'fig:model_error_spectra');
    end
    close(fig);
end

function D = local_bimodal_data(C, paper)
    % Two-peaked sea (BM): median record at the discrepancy q and at the
    % best q, and the frequency spectrum and directional distribution of all
    % records (SBE AR(2)).
    T = C(contains(C.StudyTags, "BM_bimodal") & C.Solver == paper.main, :);
    if isempty(T), error('No BM_bimodal cases in the catalog.'); end
    base = unique(T.BaseID); base = base(1);
    [D.id, D.r] = local_median_record(C, base, paper.main, paper.mode);
    D.R = local_load_case(C, D.id);
    D.err = [local_catalog_value(C, D.id, paper.main, paper.mode, 'SpectrumRelError'), ...
             local_catalog_value(C, D.id, paper.main, paper.best, 'SpectrumRelError')];
    ids = unique(C.CaseID(C.BaseID == base));
    D.n = numel(ids);
    b = D.R.inverse.beta_deg(:); w = D.R.inverse.omega_abs(:);
    db = local_spacing(deg2rad(b)); dw = local_spacing(w);
    D.Sw = []; D.Sb = [];
    for k = 1:numel(ids)
        R = local_load_case(C, ids(k));
        X = local_spectrum(R, paper.main, paper.mode);
        D.Sw(:, k) = X * db;                                     % frequency spectrum
        D.Sb(:, k) = local_side((X.' * dw).', b).';                    % directional distribution, per side
        if ids(k) == D.id, D.kmed = k; end
    end
    St = D.R.truth.sdir_on_inverse_grid;
    D.Swt = St * db; D.Sbt = local_side((St.' * dw).', b).';
    D.w = w; D.b = b;
    D.err_all = T.SpectrumRelError(T.SelectionMode == paper.mode);
end

function local_fig_bimodal(D, paper, style, dirs)
    % (a)-(c) polar: simulated, SBE AR(1) with aCM, with the best
    % q; (d) frequency spectrum and (e) directional distribution, all records.
    R = D.R;
    St = R.truth.sdir_on_inverse_grid;
    clim_log = log10(max(St(:))) + [-paper.log_decades 0];
    wmax = local_energy_extent(R.inverse.omega_abs, St, R.inverse.beta_rad);
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.72, [60 60 1300 940]);
    tl = tiledlayout(fig, 2, 6, 'TileSpacing', 'compact', 'Padding', 'tight');
    Sx = {St, local_spectrum(R, paper.main, paper.mode), local_spectrum(R, paper.main, paper.best)};
    ttl = ["simulated", "SBE", "SBE, best $q$"];
    for j = 1:3
        ax = nexttile(tl, [1 2]);
        local_polar(ax, R.inverse.omega_abs, R.inverse.beta_deg, Sx{j}, clim_log, wmax, fs);
        local_label(ax, j, style, fs, ttl(j));
    end
    local_add_colorbar(ax, fs);
    cb = [0.10 0.30 0.80];
    % (d) frequency spectrum
    ax = nexttile(tl, [1 3]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    top = max(D.Swt); fl = top * 10^(-paper.slice_decades);
    cl = @(x) max(x, fl);
    fill(ax, [D.w; flipud(D.w)], [cl(min(D.Sw, [], 2)); flipud(cl(max(D.Sw, [], 2)))], cb, ...
        'FaceAlpha', 0.25, 'EdgeColor', 'none', 'DisplayName', 'records, min--max');
    plot(ax, D.w, cl(D.Sw(:, D.kmed)), '-', 'Color', cb, 'LineWidth', 1.4, 'DisplayName', 'median record');
    plot(ax, D.w, cl(D.Swt), 'k-', 'LineWidth', 1.8, 'DisplayName', 'simulated');
    k1 = find(D.Swt > 1e-3 * top, 1, 'first'); k2 = find(D.Swt > 1e-3 * top, 1, 'last');
    xlim(ax, [D.w(max(1, k1 - 3)), D.w(min(numel(D.w), k2 + 3))]);
    set(ax, 'YScale', 'log'); ylim(ax, [fl, 3 * max([top; max(D.Sw(:))])]);
    local_log_ticks(ax, [fl, 3 * top]);
    xlabel(ax, '$\omega$ [rad/s]', 'Interpreter', 'latex');
    ylabel(ax, '$S(\omega)$', 'Interpreter', 'latex');
    local_axes_style(ax, fs);
    local_label(ax, 4, style, fs, 'frequency spectrum');
    local_legend(ax, fs, 3, 'south');
    % (e) directional distribution, per side
    ax = nexttile(tl, [1 3]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    [bm, Sbm] = local_mirror(D.b, D.Sb.', paper); Sbm = Sbm.';
    [~, Sbtm] = local_mirror(D.b, D.Sbt(:), paper);
    fill(ax, [bm; flipud(bm)], [min(Sbm, [], 2); flipud(max(Sbm, [], 2))], cb, ...
        'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    plot(ax, bm, Sbm(:, D.kmed), '-', 'Color', cb, 'LineWidth', 1.4, 'HandleVisibility', 'off');
    plot(ax, bm, Sbtm, 'k-', 'LineWidth', 1.8, 'HandleVisibility', 'off');
    local_dir_axis(ax, bm, paper);
    ylim(ax, [0, 1.2 * max([D.Sbt; D.Sb(:)])]);
    xlabel(ax, '$\beta$ [deg]', 'Interpreter', 'latex');
    ylabel(ax, '$\int S(\omega,\beta)\,\mathrm{d}\omega$', 'Interpreter', 'latex');
    local_axes_style(ax, fs);
    local_label(ax, 5, style, fs, 'directional distribution');
    name = 'S5_fig_bimodal';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        cap = sprintf(['Two-peaked sea, $U = 0$: wind sea ($T_p = 9$~s, $180^\\circ$, $s = 2$) and ' ...
            'swell ($T_p = 15$~s, $120^\\circ$, $s = 10$) with equal energy. (a) Simulated; (b) aCM ' ...
            'and (c) the best single $q$ ($\\varepsilon_S = %.2f$ and %.2f; median aCM record, ' ...
            '%d of %d). (d) Frequency spectrum and (e) directional distribution per side: simulated ' ...
            '(black), median record (line), range over the records (band). $\\varepsilon_S$: ' ...
            'median %.2f [%.2f, %.2f].'], ...
            D.err(1), D.err(2), D.r, D.n, median(D.err_all), min(D.err_all), max(D.err_all));
        cap = local_rule_text(cap, paper);
        local_write_figure_tex(dirs.paper, name, cap, 'fig:bimodal');
    end
    close(fig);
end

function D = local_modes_data(C, paper, repo_root, tag)
    % Frequency spectrum estimated with N_m = 2, 4, 6, 8 modes in the inverse
    % model (SBE AR(2)); the same record for every N_m (the median record of
    % N_m = 8), so only the inverse model differs. REVISION 19: also the
    % directional estimates of the smallest and largest model (polar panels).
    T = C(contains(C.StudyTags, tag) & C.Solver == paper.main, :);
    if isempty(T), error('No %s cases in the catalog.', tag); end
    D.Tp = T.Tp(1); D.U = T.U(1);
    nm = unique(T.Nm).';
    base = unique(T.BaseID(T.Nm == max(nm)));
    [~, r] = local_median_record(C, base(1), paper.main, paper.mode);
    D.nm = nm; D.r = r; D.n = local_n_records(C, base(1));
    D.S = cell(numel(nm), 1); D.Sdir = cell(numel(nm), 1); D.err = nan(numel(nm), 1);
    for i = 1:numel(nm)
        b = unique(T.BaseID(T.Nm == nm(i)));
        id = b(1) + sprintf("_r%02d", r);
        R = local_load_case(C, id);
        dw = local_spacing(deg2rad(R.inverse.beta_deg(:)));
        D.Sdir{i} = local_spectrum(R, paper.main, paper.mode);
        D.S{i} = D.Sdir{i} * dw;
        D.err(i) = local_catalog_value(C, id, paper.main, paper.mode, 'SpectrumRelError');
    end
    D.w = R.inverse.omega_abs(:); D.b = R.inverse.beta_deg(:); D.beta_rad = R.inverse.beta_rad(:);
    D.Stdir = R.truth.sdir_on_inverse_grid;
    D.St = D.Stdir * dw;
    [D.wn, D.wn_name] = local_wet_bending(repo_root);
end

function [wm, wl] = local_resonance_markers(wn, names, U)
    % Absolute frequencies at which the wet modes are excited: omega_n at
    % U = 0; at U > 0 omega_n for beam seas and the root of
    % omega + (U/g) omega^2 = omega_n for head seas.
    wm = []; wl = strings(0, 1);
    for j = 1:numel(wn)
        if U <= 0
            wm(end+1) = wn(j); wl(end+1) = names(j); %#ok<AGROW>
        else
            a = U / 9.81;
            wh = (-1 + sqrt(1 + 4 * a * wn(j))) / (2 * a);
            wm(end+1) = wh; wl(end+1) = sprintf('%s met in head seas', names(j)); %#ok<AGROW>
            wm(end+1) = wn(j); wl(end+1) = sprintf('%s in beam seas', names(j)); %#ok<AGROW>
        end
    end
end

function local_resonance_curves(ax, wn, names, U, b, wmax)
    % FIX 23: in a polar plot of local_polar, the absolute frequency at which
    % a wave from heading beta meets the wet bending mode in encounter
    % frequency: omega + a omega^2 = omega_n, a = -U cos(beta) / g (head seas
    % at 180 deg). Drawn over the heading range of the plot, mirrored.
    b = double(b(:)).';
    bf = linspace(min(b), 360 - min(b), 300);
    for j = 1:numel(wn)
        if ~(contains(names(j), "2-node") || contains(names(j), "3-node")), continue; end
        a = -U * cosd(bf) / 9.81;
        w = wn(j) * ones(size(bf));
        nz = abs(a) > 1e-9;
        d = 1 + 4 * a(nz) * wn(j);
        wr = (-1 + sqrt(max(d, 0))) ./ (2 * a(nz));
        wr(d < 0) = NaN;
        w(nz) = wr;
        w(w > wmax) = NaN;
        plot(ax, w .* cosd(bf), w .* sind(bf), '--', 'Color', 'w', 'LineWidth', 0.9);
    end
end

function y = local_nan_below(x, fl)
    % REVISION 19: values below the axis are kept and drawn off the axis
    % (clipped by the axes), not removed; zero/negative values are set just
    % below the axis so that the log scale can draw them
    y = x; y(y < fl) = fl / 100;
end

function local_fig_modes(Dl, paper, style, dirs)
    % One row per speed (U = 0, then 10 m/s): (left) frequency spectrum with
    % 2-8 modes in the inverse model; (middle, right) the directional
    % estimate with the largest and the smallest model, polar form, to show
    % where the small model puts the energy it cannot otherwise explain.
    % REVISION 19: replaces the resonance lines and the best-q column.
    nr = numel(Dl);
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.34 * nr + 0.06, [60 60 1400 480 * nr]);
    tl = tiledlayout(fig, nr, 4, 'TileSpacing', 'compact', 'Padding', 'tight');
    col = [0.80 0.25 0.10; 0.93 0.60 0.10; 0.30 0.65 0.35; 0.10 0.30 0.80];
    ls = {'-', '--', '-.', '-'}; lw = [1.3 1.1 1.1 1.3];
    rows = strings(nr, 1); k = 0;
    for r = 1:nr
        D = Dl{r};
        top = max(D.St); fl = top * 10^(-paper.slice_decades);
        keep = find(D.St > fl, 1, 'last');
        wmax = D.w(min(numel(D.w), keep + 3));
        wmin = D.w(max(1, find(D.St > fl, 1, 'first') - 3));
        ytop = 3 * max([top; cellfun(@max, D.S(:))]);
        clipnan = @(x) local_nan_below(x, fl);
        ord = [numel(D.nm), 1:numel(D.nm)-1];
        % spectrum
        ax = nexttile(tl, [1 2]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        hs = plot(ax, D.w, clipnan(D.St), 'k-', 'LineWidth', 1.8, 'DisplayName', 'simulated');
        h = gobjects(numel(D.nm), 1);
        for i = ord
            c = col(min(i, size(col, 1)), :);
            kk = min(i, numel(ls));
            h(i) = plot(ax, D.w, clipnan(D.S{i}), ls{kk}, 'Color', c, 'LineWidth', lw(kk), ...
                'DisplayName', sprintf('$N_m = %d$', D.nm(i)));
        end
        uistack(hs, 'top');
        set(ax, 'YScale', 'log'); ylim(ax, [fl, ytop]); local_log_ticks(ax, [fl, ytop]);
        xlim(ax, [wmin wmax]);
        if r == nr, xlabel(ax, '$\omega$ [rad/s]', 'Interpreter', 'latex'); end
        ylabel(ax, '$S(\omega)$', 'Interpreter', 'latex');
        local_axes_style(ax, fs);
        k = k + 1; local_label(ax, k, style, fs, sprintf('$U = %g$ m/s', D.U));
        if r == 1
            legend(ax, [hs; h], 'Interpreter', 'latex');
            local_legend(ax, fs, numel(D.nm) + 1, 'north');
        end
        % polar: largest and smallest model
        clim_log = log10(max(D.Stdir(:))) + [-paper.log_decades 0];
        wpol = local_energy_extent(D.w, D.Stdir, D.beta_rad);
        for i = [numel(D.nm), 1]
            ax = nexttile(tl);
            local_polar(ax, D.w, D.b, D.Sdir{i}, clim_log, wpol, fs);
            if i == 1 && D.U > 0   % FIX 23: absolute frequencies at which the bending resonances are met
                local_resonance_curves(ax, D.wn, D.wn_name, D.U, D.b, wpol);
            end
            k = k + 1; local_label(ax, k, style, fs, sprintf('$N_m = %d$, $U = %g$ m/s', D.nm(i), D.U));
        end
        local_add_colorbar(ax, fs);
        e = strings(numel(D.nm), 1);
        for i = 1:numel(D.nm)
            e(i) = sprintf('%d: %.2f', D.nm(i), D.err(i));
        end
        a0 = char('a' + 3 * (r - 1));
        rows(r) = sprintf(['(%s)--(%s) $U = %g$~m/s, record %d of %d ($\\varepsilon_S$ per $N_m$: %s)'], ...
            a0, char(a0 + 2), D.U, D.r, D.n, strjoin(e, '; '));
    end
    name = 'S5_fig_modes';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        nmax = Dl{1}.nm(end); nmin = Dl{1}.nm(1);
        k2 = find(contains(Dl{1}.wn_name, "2-node"), 1);
        w2 = NaN; if ~isempty(k2), w2 = Dl{1}.wn(k2); end
        cap = sprintf(['SBE with $N_m = 2$, 4, 6 and 8 modes in the inverse model (spread sea, ' ...
            '$T_p = 9$~s; median record for $N_m = 8$): %s. Left: frequency spectrum, simulated ' ...
            '(black), %d decades; $N_m = 4$ and 6 approximately coincide with $N_m = 8$. Middle and right: ' ...
            '$N_m = %d$ and $%d$, polar form as in Fig.~\\ref{fig:why_smoothness} (radius: absolute ' ...
            'frequency); dashed in the right panel: absolute frequencies at which the encounter frequency ' ...
            'equals the wet 2-node and 3-node bending frequencies. ' ...
            'With $N_m = 2$ at $U = 10$~m/s the false energy follows the bending resonances in ' ...
            'encounter frequency: the 3-node mode (outer band) and the 2-node mode (ridge near ' ...
            '0.8~rad/s in head seas).'], ...
            strjoin(rows, '; '), paper.slice_decades, nmax, nmin);
        cap = local_rule_text(cap, paper);
        local_write_figure_tex(dirs.paper, name, cap, 'fig:modes');
    end
    close(fig);
end

function D = local_uncertainty_data(C, ref, paper)
    % SBE AR(2), Tp 9 s, U = 0 (no frequency mapping needed): for every record
    % the frequency spectrum and the direction at the peak, and for the
    % median record the posterior sd at the q of the discrepancy principle.
    D = cell(numel(ref.selection), 1);
    nm = paper.main;
    for i = 1:numel(ref.selection)
        base = ref.selection(i);
        ids = unique(C.CaseID(C.BaseID == base));
        [idm, rm] = local_median_record(C, base, nm, paper.mode);
        d = struct('n', numel(ids), 'r', rm);
        S1 = []; Pk = [];
        for k = 1:numel(ids)
            L = load(char(C.ResultFile(find(C.CaseID == ids(k), 1))), 'result');
            R = L.result;
            b = double(R.inverse.beta_deg(:)).';
            w = local_beta_weights(deg2rad(b));
            St = double(R.truth.sdir_on_inverse_grid);
            Sh = local_spectrum(R, nm, paper.mode);
            if k == 1
                d.w = double(R.inverse.omega_abs(:)); d.b = b;
                d.S1t = St * w(:);
                [~, d.kp] = max(d.S1t);
                d.Bt = local_side(St(d.kp, :), b);
            end
            S1 = [S1, Sh * w(:)]; %#ok<AGROW>
            Pk = [Pk; local_side(Sh(d.kp, :), b)]; %#ok<AGROW>
            if ids(k) == idm
                U = local_posterior(R, nm, paper.mode);
                Shr = local_spectrum(R, nm, paper.mode, false);   % FIX 23: unclipped, as the bounds
                d.S1m = Shr * w(:);
                d.sd1 = double(U.sd_integrated(:));
                d.Bm = local_side(Shr(d.kp, :), b);
                sdb = double(U.sd(d.kp, :));
                sdb(abs(b - 180) > 1e-9) = sdb(abs(b - 180) > 1e-9) / 2;   % per side, as local_side
                d.sdB = sdb;
                d.cov = U.coverage_2sd;
            end
        end
        d.S1 = S1; d.P = Pk;
        d.single = numel(b) == 1;
        cv = C.Coverage2sd(C.BaseID == base & C.Solver == nm & C.SelectionMode == paper.mode);
        d.cov_med = median(cv, 'omitnan');
        D{i} = d;
    end
end

function w = local_beta_weights(beta_rad)
    % Integration weights over heading (cell widths), as in Script 03.
    x = beta_rad(:); n = numel(x);
    if n == 1, w = 1; return; end
    e = zeros(n + 1, 1);
    e(2:n) = 0.5 * (x(1:end-1) + x(2:end));
    e(1) = x(1) - 0.5 * (x(2) - x(1)); e(end) = x(end) + 0.5 * (x(end) - x(end-1));
    w = diff(e);
end

function local_fig_uncertainty(D, paper, style, dirs)
    % (a) unidirectional and (b) spread sea: frequency spectrum; (c) spread
    % sea: directional distribution at the peak. Truth, median record with
    % its posterior +-2 sd, and the range over the records.
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.36, [60 60 1300 500]);
    tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'tight');
    cb = [0.10 0.30 0.80]; co = [0.85 0.33 0.10];
    panels = {D{1}, 'freq'; D{2}, 'freq'; D{2}, 'dir'};
    for p = 1:3
        d = panels{p,1};
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        if strcmp(panels{p,2}, 'freq')
            x = d.w; tr = d.S1t; md = d.S1m; sd = d.sd1;
            lo = min(d.S1, [], 2); hi = max(d.S1, [], 2);
            xl = '$\omega$ [rad/s]'; yl = '$S(\omega)$';
            keep = find(tr > 1e-3 * max(tr), 1, 'last');
            xr = [x(1), x(min(numel(x), round(keep * 1.15)))];
        else
            [x, tr] = local_mirror(d.b(:), d.Bt(:), paper);
            [~, md] = local_mirror(d.b(:), d.Bm(:), paper);
            [~, sd] = local_mirror(d.b(:), d.sdB(:), paper);
            [~, lo] = local_mirror(d.b(:), min(d.P, [], 1).', paper);
            [~, hi] = local_mirror(d.b(:), max(d.P, [], 1).', paper);
            xl = '$\beta$ [$^\circ$]'; yl = '$S(\omega_p, \beta)$';
            xr = [min(x) max(x)];
        end
        fill(ax, [x; flipud(x)], [lo; flipud(hi)], cb, 'FaceAlpha', 0.18, 'EdgeColor', 'none', ...
            'DisplayName', sprintf('records, min--max (%d)', d.n));
        fill(ax, [x; flipud(x)], [md + 2 * sd; flipud(max(md - 2 * sd, 0))], co, ...
            'FaceAlpha', 0.25, 'EdgeColor', 'none', 'DisplayName', 'posterior $\pm 2\sigma$, median record');
        plot(ax, x, md, '-', 'Color', cb, 'LineWidth', 1.4, 'DisplayName', 'median record');
        plot(ax, x, tr, 'k-', 'LineWidth', 1.8, 'DisplayName', 'simulated');
        xlim(ax, xr); ylim(ax, [0, 1.1 * max([hi; tr; md + 2 * sd])]);
        xlabel(ax, xl, 'Interpreter', 'latex'); ylabel(ax, yl, 'Interpreter', 'latex');
        if strcmp(panels{p,2}, 'dir'), local_dir_axis(ax, x, paper); end
        local_axes_style(ax, fs);
        local_label(ax, p, style, fs, ifelse(p == 1, 'unidirectional', ...
            ifelse(p == 2, 'spread', 'spread, direction at the peak')));
        if p == 1, local_legend(ax, fs, 4, 'north'); end
    end
    name = 'S6_fig_uncertainty';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        cap = sprintf(['Uncertainty bounds of the SBE, $T_p = 9$~s, $U = 0$: frequency spectrum ' ...
            'of (a) the unidirectional and (b) the spread sea; (c) spread sea, directional ' ...
            'distribution per side at the peak ($\\omega_p = %.2f$~rad/s), mirrored about ' ...
            '$180^\\circ$. Black: simulated; blue line: unclipped estimate of the median record ' ...
            '(%d and %d of %d); orange: its conditional posterior credible interval, $\\pm 2\\sigma$ ' ...
            '(lower bounds below zero are drawn at zero); blue band: range of the (clipped) estimates ' ...
            'over the records, which is not a credible interval. Coverage, median over the ten ' ...
            'records rather than of the records shown: %.0f\\,\\%% and %.0f\\,\\%%.'], ...
            D{2}.w(D{2}.kp), D{1}.r, D{2}.r, D{2}.n, 100 * D{1}.cov_med, 100 * D{2}.cov_med);
        cap = local_rule_text(cap, paper);
        local_write_figure_tex(dirs.paper, name, cap, 'fig:uncertainty');
    end
    close(fig);
end

function local_write_coverage_tex(K, file)
    fid = fopen(file, 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_05_build_manuscript_outputs.m\n');
    fprintf(fid, ['%% Fraction of energetic frequency lines (S > 1%% of the peak) where the ' ...
        'error of the frequency spectrum is within +-2 posterior sd; median [min, max] over the records\n']);
    sv = intersect(["sbe_rw", "sbe_ar2"], unique(string(K.Solver)), 'stable');   % REVISION 20
    lab_s = struct('sbe_rw', 'SBE AR(1)', 'sbe_ar2', 'SBE AR(2)');
    fprintf(fid, '\\begin{tabular}{@{}lrr %s@{}}\n\\toprule\n', repmat('c', 1, numel(sv)));
    hdr = 'Sea & $T_p$ [s] & $U$ [m/s]';
    if numel(sv) == 1, hdr = [hdr ' & coverage'];
    else, for nm = sv, hdr = [hdr ' & ' lab_s.(char(nm))]; end, end
    fprintf(fid, '%s \\\\\n\\midrule\n', hdr);
    keys = unique(K(:, {'SeaType', 'Tp', 'U'}), 'rows');
    keys = sortrows(keys, {'SeaType', 'Tp', 'U'});
    last = "";
    for i = 1:height(keys)
        sea = string(keys.SeaType(i)); lab = "";
        if sea ~= last
            if last ~= "", fprintf(fid, '\\addlinespace\n'); end
            lab = ifelse(sea == "single", "unidirectional", "spread"); last = sea;
        end
        fprintf(fid, '%s & %g & %g', lab, keys.Tp(i), keys.U(i));
        for nm = sv
            m = K.SeaType == keys.SeaType(i) & K.Tp == keys.Tp(i) & K.U == keys.U(i) & K.Solver == nm;
            if ~any(m), fprintf(fid, ' & --'); continue; end
            x = K(find(m, 1), :);
            fprintf(fid, ' & %.0f [%.0f, %.0f]\\,\\%%', 100 * x.CoverageMedian, ...
                100 * x.CoverageMin, 100 * x.CoverageMax);
        end
        fprintf(fid, ' \\\\\n');
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
end

function D = local_selection_data(C, ref, paper)
    % REVISION 19: per-q curves of SBE AR(2) from the noise study (Script 03),
    % for the median record of the two reference cases, with both noise
    % models: error against the truth, discrepancy misfit / target (equal
    % weights), profiled log-likelihood (equal and sampling-error weights),
    % and the q chosen by each rule (exact / refined).
    D = cell(numel(ref.selection), 1);
    for i = 1:numel(ref.selection)
        [id, r] = local_median_record(C, ref.selection(i), paper.main, paper.mode);
        R = local_load_raw(C, id);
        NS = R.noise_study.(char(paper.main)); E = R.solvers.(char(paper.main)).noise_study;
        d = struct('id', id, 'r', r, 'n', local_n_records(C, ref.selection(i)));
        d.q = double(NS.q_grid(:));
        d.err = [NS.grid.equal.err(:), NS.grid.sampling.err(:)];
        d.ll = [NS.grid.equal.ll(:), NS.grid.sampling.ll(:)];
        d.ratio = double(NS.grid.equal.misfit(:)) / double(NS.target.equal);
        m = ["disc_equal", "ml_equal", "ml_sampling", paper.best];   % the global rules
        d.qs = arrayfun(@(x) double(E.(char(x)).q), m);
        d.es = arrayfun(@(x) double(E.(char(x)).err), m);
        d.sea = string(R.case.input.sea_type);
        D{i} = d;
    end
end

function local_fig_selection(D, paper, style, dirs)
    % Columns: unidirectional, spread. Rows: (1) error against q (known only
    % in simulation), equal weights (solid) and sampling-error weights
    % (dashed); (2) what the discrepancy principle computes from the data;
    % (3) what the marginal likelihood computes, with each noise model.
    % Dotted vertical lines carry each rule's q through all rows.
    % REVISION 22: the spread sea only, as one row of three panels
    D = D(end); nc = 1;
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.38, [60 60 1300 500]);   % FIX 23: taller
    tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'tight');
    % rule: marker, colour, filled, legend, weighting column (1 equal, 2 sampling)
    mk = {'o', [0.85 0.33 0.10], true,  'DP-E', 1; ...
          '^', [0.47 0.67 0.19], false, 'ML-E', 1; ...
          '^', [0.49 0.18 0.56], true,  'ML-S', 2; ...
          's', [0 0 0],          false, 'best-E', 1};
    seaname = @(s) string(ifelse(any(contains(s, ["single", "uni"])), "unidirectional", "spread"));
    % FIX 23: short one-line labels; the criteria are named in the caption
    ylab = {{'$\varepsilon_S$'}, {'misfit / expected misfit'}, {'$-\log L$ (scaled)'}};
    ls = {'-', '--'};
    for i = 1:nc
        d = D{i};
        ok = d.q >= paper.q_range(1) & d.q <= paper.q_range(2);
        nll = nan(size(d.ll));
        for c = 1:2
            l = d.ll(:, c); l(~isfinite(l) | ~ok) = NaN;
            y = max(l, [], 'omitnan') - l; nll(:, c) = y / max(y, [], 'omitnan');
        end
        for row = 1:3
            ax = nexttile(tl, row); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
            for m = 1:4
                xline(ax, d.qs(m), ':', 'Color', mk{m,2}, 'LineWidth', 1.0, 'HandleVisibility', 'off');
            end
            switch row
                case 1   % error, both weightings; every rule at its own weighting
                    for c = 1:2
                        y = d.err(:, c); okr = ok & isfinite(y);
                        plot(ax, d.q(okr), y(okr), ls{c}, 'Color', 'k', 'LineWidth', 1.2, ...
                            'HandleVisibility', 'off');
                    end
                    for m = 1:4
                        plot(ax, d.qs(m), d.es(m), mk{m,1}, 'MarkerSize', 8, 'LineWidth', 1.3, ...
                            'Color', mk{m,2}, 'MarkerFaceColor', ifelse(mk{m,3}, mk{m,2}, 'none'), ...
                            'DisplayName', mk{m,4});
                    end
                    yy = d.err(ok, :); yy = [yy(isfinite(yy)); d.es(:)];
                    set(ax, 'YScale', 'log'); local_log_ticks(ax, yy);
                    ylim(ax, [0.7 * min(yy), 1.4 * max(yy)]);   % REVISION 19: markers not cut off
                case 2   % discrepancy (equal weights): smallest q where the ratio reaches 1
                    y = d.ratio; okr = ok & isfinite(y) & y > 0;
                    plot(ax, d.q(okr), y(okr), 'k-', 'LineWidth', 1.2, 'HandleVisibility', 'off');
                    yline(ax, 1, '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.9, 'HandleVisibility', 'off');
                    plot(ax, d.qs(1), 1, mk{1,1}, 'MarkerSize', 8, 'LineWidth', 1.3, ...
                        'Color', mk{1,2}, 'MarkerFaceColor', mk{1,2}, 'HandleVisibility', 'off');
                    set(ax, 'YScale', 'log'); local_log_ticks(ax, y(okr));
                case 3   % likelihood, both noise models: the minimum of -log L
                    for c = 1:2
                        y = nll(:, c); okr = ok & isfinite(y);
                        plot(ax, d.q(okr), y(okr), ls{c}, 'Color', 'k', 'LineWidth', 1.2, ...
                            'HandleVisibility', 'off');
                    end
                    for m = 2:3
                        c = mk{m,5}; y = nll(:, c); okr = ok & isfinite(y);
                        ym = interp1(log(d.q(okr)), y(okr), log(d.qs(m)), 'linear', 'extrap');
                        plot(ax, d.qs(m), ym, mk{m,1}, 'MarkerSize', 8, 'LineWidth', 1.3, ...
                            'Color', mk{m,2}, 'MarkerFaceColor', ifelse(mk{m,3}, mk{m,2}, 'none'), ...
                            'HandleVisibility', 'off');
                    end
                    ylim(ax, [-0.05 1.05]);
            end
            set(ax, 'XScale', 'log'); xlim(ax, paper.q_range);
            ax.XMinorGrid = 'off'; ax.YMinorGrid = 'off';
            qt = 10.^(ceil(log10(paper.q_range(1))):6:floor(log10(paper.q_range(2))));   % FIX 23: decades every 6
            xticks(ax, qt);
            xticklabels(ax, arrayfun(@(e) sprintf('$10^{%d}$', round(log10(e))), qt, 'UniformOutput', false));
            ylabel(ax, ylab{row}, 'Interpreter', 'latex');
            xlabel(ax, '$q$', 'Interpreter', 'latex');
            local_axes_style(ax, fs);
            k = row;
            if row == 1
                local_label(ax, k, style, fs, sprintf('%s sea, record %d of %d', seaname(d.sea), d.r, d.n));
            else
                local_label(ax, k, style, fs, strjoin(ylab{row}, ' '));
            end
            if row == 1 && i == 1, local_legend(ax, fs, 4, 'north'); end   % FIX 23: one row
        end
    end
    name = 'S3_fig_selection';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        parts = strings(0, 1);
        for i = 1:nc
            d = D{i};
            parts(end+1) = sprintf(['%s: $\\varepsilon_S = %s$ (discrepancy), $%s$ (likelihood, ' ...
                'equal weights), $%s$ (likelihood, sampling-error weights), $%s$ (best $q$)'], ...
                seaname(d.sea), local_num(d.es(1)), local_num(d.es(2)), local_num(d.es(3)), ...
                local_num(d.es(4))); %#ok<AGROW>
        end
        cap = sprintf(['Regularisation-parameter selection by the discrepancy principle and the ' ...
            'joint marginal likelihood (SBE AR(1), spread sea, $T_p = 9$~s, $U = 0$; median record ' ...
            '%d of %d). (a) Error $\\varepsilon_S$ against $q$ (known only in simulation); best-E: ' ...
            'the $q$ with the smallest error under equal weights. (b) Discrepancy principle, equal ' ...
            'weights: misfit over its expected value; it takes the smallest $q$ where the ratio ' ...
            'reaches 1. (c) Profiled joint marginal likelihood, Eqs.~\\eqref{eq:marginal_integral}--' ...
            '\\eqref{eq:marginal_likelihood}: negative log-likelihood, each curve scaled independently ' ...
            'to $[0, 1]$; it takes the minimum. In (a) and (c), solid: equal weights; dashed: ' ...
            'sampling-error weights. Dotted vertical lines: the selected $q$. %s.'], ...
            D{1}.r, D{1}.n, strjoin(parts, '; '));
        local_write_figure_tex(dirs.paper, name, cap, 'fig:selection');
    end
    close(fig);
end

function local_log_ticks(ax, y)
    % Readable log ticks: 1, 2, 5 x 10^k over a short range, decades over a
    % long one; no minor grid.
    ax.XMinorGrid = 'off'; ax.YMinorGrid = 'off';
    y = y(isfinite(y) & y > 0);
    if isempty(y), return; end
    k = floor(log10(min(y))):ceil(log10(max(y)));
    if numel(k) > 3
        tk = 10.^k; tk = tk(tk >= min(y) / 10 & tk <= max(y) * 10);
        yticks(ax, tk);
        yticklabels(ax, arrayfun(@(e) sprintf('$10^{%d}$', round(log10(e))), tk, 'UniformOutput', false));
        return
    end
    tk = unique(reshape([1; 2; 5] * 10.^k, 1, []));
    tk = tk(tk >= min(y) / 1.5 & tk <= max(y) * 1.5);
    if numel(tk) < 2, return; end
    yticks(ax, tk);
    yticklabels(ax, arrayfun(@(v) sprintf('%g', v), tk, 'UniformOutput', false));
end

function y = ifelse(c, a, b)
    if c, y = a; else, y = b; end
end

function lg = local_legend(ax, fs, ncol, tile)
    % Legends never sit on the data: one row above the plot area (above the
    % whole layout when the axes are part of a tiled layout; tile = 'south'
    % puts a second legend below the layout).
    if nargin < 4, tile = 'north'; end
    lg = legend(ax, 'Interpreter', 'latex', 'FontSize', fs - 1, 'Box', 'off', ...
        'Orientation', 'horizontal');
    if ncol > 0, lg.NumColumns = ncol; end
    if isa(ax.Parent, 'matlab.graphics.layout.TiledChartLayout')
        lg.Layout.Tile = tile;
    else
        lg.Location = 'northoutside';
    end
end

function local_label(ax, k, style, fs, working_title)
    if style == "working"
        title(ax, working_title, 'Interpreter', 'latex', 'FontSize', fs);
    else
        local_panel_letter(ax, k, fs);
    end
end

function local_write_sensing_table(D0, D4, ref, base)
    % Sensing arrangement and the dimensions of the inverse systems.
    T = table();
    for i = 1:numel(D4.grid)
        g = D4.grid{i};
        T = [T; table(string(sprintf('%d deg', ref.grid_deg(i))), g.Nb_unfolded, g.Nb, ...
            numel(g.w), g.n_data, numel(g.w) * g.Nb, numel(g.w) * g.n_data, ...
            median(local_eff_rank(g.svn, 1 / sqrt(ref.noise_segments(1)))), ...
            'VariableNames', {'HeadingGrid', 'NbetaUnfolded', 'NbetaFolded', 'Lines', ...
            'DataPerLine', 'UnknownsTotal', 'DataTotal', 'MedianEffRankNoise'})]; %#ok<AGROW>
    end
    writetable(T, base + ".csv");
    fid = fopen(base + ".tex", 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_05_build_manuscript_outputs.m\n');
    fprintf(fid, '%% Sensors: %d %s, x = %s m (beam %.0f m)\n', D0.n_sensors, D0.sensor_type, ...
        mat2str(round(D0.x_sensor(:).', 1)), D0.L);
    fprintf(fid, '\\begin{tabular}{lrrrrrr}\n\\toprule\n');
    fprintf(fid, ['Heading grid & $N_\\beta$ & $N_\\beta$ folded & lines $K$ & data per line & ' ...
        'unknowns & median eff.\\ rank$^a$ \\\\\n\\midrule\n']);
    for i = 1:height(T)
        fprintf(fid, '%s & %d & %d & %d & %d & %d & %g \\\\\n', ...
            replace(T.HeadingGrid(i), " deg", "$^\circ$"), T.NbetaUnfolded(i), T.NbetaFolded(i), ...
            T.Lines(i), T.DataPerLine(i), T.UnknownsTotal(i), T.MedianEffRankNoise(i));
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fprintf(fid, ['%% $^a$ number of $\\sigma_i/\\sigma_1 \\geq 1/\\sqrt{%d}$ (data noise for %d Welch ' ...
        'segments), median over the frequency lines\n'], ref.noise_segments(1), ref.noise_segments(1));
end

function R = local_load_raw(C, id)
    % Result as stored (encounter lines at U > 0), no mapping.
    k = find(C.CaseID == id, 1);
    if isempty(k)
        error('Case not in the Script 04 catalog: %s', id);
    end
    L = load(char(C.ResultFile(k)), 'result');
    R = L.result;
    if ~isfield(R.inverse, 'Acell')
        error('%s has no saved Acell (save_Acell_bcell = true in Script 03).', id);
    end
end

function D = local_slice_data(C, ref, nm, mode)
    D = cell(numel(ref.spread_U), 1);
    for i = 1:numel(ref.spread_U)
        ids_all = unique(C.CaseID(C.BaseID == ref.spread_U(i)));
        [id_med, ~] = local_median_record(C, ref.spread_U(i), nm, mode);
        X = []; Xmed = [];
        for k = 1:numel(ids_all)
            R = local_load_case(C, ids_all(k));
            Sk = local_side(local_spectrum(R, nm, mode), R.inverse.beta_deg);
            X = cat(3, X, Sk);
            if ids_all(k) == id_med, Xmed = Sk; end
        end
        d.X = X; d.Xmed = Xmed; d.n = numel(ids_all);
        d.St = local_side(R.truth.sdir_on_inverse_grid, R.inverse.beta_deg);
        d.w = R.inverse.omega_abs(:); d.b = R.inverse.beta_deg(:);
        [~, d.kp] = max(d.St * local_spacing(deg2rad(d.b)));
        d.wmax = local_energy_extent(d.w, R.truth.sdir_on_inverse_grid, R.inverse.beta_rad);
        D{i} = d;
    end
end

%% ========================================================================
% REVISION 18: noise model x rule study (Script 03, result.noise_study)
% ========================================================================
function D = local_adaptive_data(C)
    % Two-peaked sea, SBE AR(1): median record (discrepancy, equal weights).
    T = C(contains(C.StudyTags, "BM_bimodal") & C.Solver == "sbe_rw" & ...
        C.SelectionMode == "disc_equal", :);
    if isempty(T), error('No noise-study rows for BM_bimodal (rerun Script 03, then 04).'); end
    base = unique(T.BaseID); base = base(1);
    % REVISION 22: the median record of aCM (was: of the discrepancy
    % principle), the same record as in the bimodal data
    [D.id, D.r] = local_median_record(C, base, "sbe_rw", "adapt_cm");
    D.n = local_n_records(C, base);
    R = local_load_case(C, D.id);
    E = R.solvers.sbe_rw.noise_study;
    D.modes = ["disc_equal", "ml_sampling", "adapt_cm", "adapt_ml"];
    D.err = arrayfun(@(m) local_catalog_value(C, D.id, "sbe_rw", m, 'SpectrumRelError'), D.modes);
    D.w = double(R.inverse.omega_abs(:)); D.b = double(R.inverse.beta_deg(:));
    db = local_spacing(deg2rad(D.b));
    D.St = double(R.truth.sdir_on_inverse_grid);
    D.S = cell(1, numel(D.modes));
    for i = 1:numel(D.modes), D.S{i} = max(double(E.(char(D.modes(i))).shat), 0); end
    D.S1t = D.St * db;
    D.S1 = cellfun(@(X) X * db, D.S, 'UniformOutput', false);
    % q_k on the lines of the data (= omega at U = 0)
    D.lines = D.w;
    if isfield(R, 'absolute') && isfield(R.absolute, 'lines'), D.lines = double(R.absolute.lines(:)); end
    D.qcm = E.adapt_cm.q_k / E.disc_equal.q;
    D.qml = E.adapt_ml.q_k / E.disc_equal.q;
    % the two spectral peaks: the two largest local maxima of the simulated spectrum
    x = D.S1t(:); im = find(x(2:end-1) > x(1:end-2) & x(2:end-1) >= x(3:end)) + 1;
    [~, o] = sort(x(im), 'descend'); D.kpk = sort(im(o(1:min(2, numel(o)))));
end

function D = local_adaptive_short_data(C, base, repo_root)
    % REVISION 21: one record (median error with aCM) of a unidirectional
    % sea at forward speed, on the ENCOUNTER lines of the data (raw result,
    % not mapped), with q_k / q of both adaptive rules and the wet bending
    % frequencies of the structure.
    [D.id, D.r] = local_median_record(C, base, "sbe_rw", "adapt_cm");
    D.n = local_n_records(C, base);
    R = local_load_raw(C, D.id);
    E = R.solvers.sbe_rw.noise_study;
    D.modes = ["disc_equal", "ml_sampling", "adapt_cm", "adapt_ml", "best_equal"];
    D.err = arrayfun(@(m) local_catalog_value(C, D.id, "sbe_rw", m, 'SpectrumRelError'), D.modes);
    D.we = double(R.inverse.omega_abs(:));          % raw result: the encounter lines
    if isscalar(R.inverse.beta_rad), db = 1; else, db = local_spacing(double(R.inverse.beta_rad(:))); end
    D.S1t = double(R.truth.sdir_on_inverse_grid) * db;
    D.S1 = cell(1, 4);
    for i = 1:4, D.S1{i} = max(double(E.(char(D.modes(i))).shat), 0) * db; end
    D.qcm = E.adapt_cm.q_k / E.disc_equal.q;
    D.qml = E.adapt_ml.q_k / E.disc_equal.q;
    D.qbest = E.best_equal.q / E.disc_equal.q;
    [D.wn, D.wn_name] = local_wet_bending(repo_root);
end

function local_fig_adaptive(D, paper, style, dirs)
    % (a) frequency spectrum; (b) q_k / q; (c), (d) directional distribution
    % per side at the two peaks. Global q: discrepancy (equal weights),
    % likelihood (sampling-error weights); adaptive q_k: covariance
    % matching, likelihood.
    has_short = isfield(D, 'short') && ~isempty(D.short);   % REVISION 21
    nrow = 2 + has_short;
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.35 * nrow, [60 60 1200 420 * nrow]);
    tl = tiledlayout(fig, nrow, 2, 'TileSpacing', 'compact', 'Padding', 'tight');
    col = {[0.6 0.6 0.6], [0.85 0.33 0.10], [0 0.45 0.74], [0.49 0.18 0.56]};
    ls = {'-', '-', '-', '--'};
    lw = [1.3 1.1 1.1 1.1];
    w = D.w; pk = max(D.S1t);
    sig = D.S1t > 1e-3 * pk; xl = [w(find(sig, 1)), w(find(sig, 1, 'last'))];
    % (a)
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    h = gobjects(5, 1);
    h(1) = plot(ax, w, D.S1t, 'k-', 'LineWidth', 1.8);
    nmode = 3;   % REVISION 21: aML-S dropped (DP-E, ML-S, aCM)
    for i = 1:nmode, h(i+1) = plot(ax, w, D.S1{i}, ls{i}, 'Color', col{i}, 'LineWidth', lw(i)); end
    set(ax, 'YScale', 'log'); xlim(ax, xl); ylim(ax, [1e-3 * pk, 2 * pk]);
    xline(ax, w(D.kpk), ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    xlabel(ax, '$\omega$ [rad/s]'); ylabel(ax, '$S(\omega)$');
    local_axes_style(ax, fs); local_panel_letter(ax, 1, fs);
    % (b) only the lines inside the panel (yyaxis clipping is ignored in vector export)
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    in = D.lines >= xl(1) & D.lines <= xl(2);
    S1l = interp1(w, D.S1t, D.lines, 'linear', 0);
    yyaxis(ax, 'right');
    area(ax, D.lines(in), S1l(in) / pk, 'FaceColor', [0.9 0.9 0.9], 'EdgeColor', 'none');
    ylim(ax, [0 1.05]); set(ax, 'YTick', [], 'YColor', 'none');
    yyaxis(ax, 'left');
    plot(ax, D.lines(in), D.qcm(in), '-', 'Color', col{3}, 'LineWidth', 1.2);
    yline(ax, 1, ':', 'Color', col{1});
    set(ax, 'YScale', 'log', 'YColor', 'k', 'Layer', 'top');
    yyaxis(ax, 'right'); xlim(ax, xl); yyaxis(ax, 'left'); xlim(ax, xl);
    xlabel(ax, '$\omega$ [rad/s]'); ylabel(ax, '$q_k / q$');
    local_axes_style(ax, fs); local_panel_letter(ax, 2, fs);
    % (c), (d)
    for p = 1:numel(D.kpk)
        kk = D.kpk(p);
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        [bm, y] = local_mirror(D.b, local_side(D.St(kk, :), D.b).', paper);
        plot(ax, bm, y, 'k-', 'LineWidth', 1.8);
        for i = 1:nmode
            [~, y] = local_mirror(D.b, local_side(D.S{i}(kk, :), D.b).', paper);
            plot(ax, bm, y, ls{i}, 'Color', col{i}, 'LineWidth', lw(i));
        end
        local_dir_axis(ax, bm, paper);
        xlabel(ax, '$\beta$ [deg]'); ylabel(ax, '$S(\omega, \beta)$');
        local_axes_style(ax, fs); local_panel_letter(ax, 2 + p, fs);
    end
    if has_short
        % (e), (f) REVISION 21: unidirectional sea, T_p = 5 s, U = 10 m/s, on
        % the encounter lines; dotted: wet bending frequencies
        Ds = D.short; we = Ds.we; pks = max(Ds.S1t);
        sg = Ds.S1t > 1e-3 * pks; xs = [we(find(sg, 1)), we(find(sg, 1, 'last'))];
        wnx = Ds.wn(Ds.wn > xs(1) & Ds.wn < max(we));   % show the first mode above the band
        if ~isempty(wnx), xs(2) = max(xs(2), min(1.05 * min(wnx), max(we))); end
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        plot(ax, we, Ds.S1t, 'k-', 'LineWidth', 1.8);
        for i = 1:4, plot(ax, we, Ds.S1{i}, ls{i}, 'Color', col{i}, 'LineWidth', lw(i)); end
        set(ax, 'YScale', 'log'); xlim(ax, xs); ylim(ax, [1e-3 * pks, 2 * pks]);
        for j = 1:numel(Ds.wn)
            if Ds.wn(j) > xs(1) && Ds.wn(j) < xs(2), xline(ax, Ds.wn(j), ':', 'Color', [0.3 0.3 0.3]); end
        end
        xlabel(ax, '$\omega_e$ [rad/s]'); ylabel(ax, '$S(\omega_e)$');
        local_axes_style(ax, fs); local_panel_letter(ax, 5, fs);
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        in = we >= xs(1) & we <= xs(2);
        yyaxis(ax, 'right');
        area(ax, we(in), Ds.S1t(in) / pks, 'FaceColor', [0.9 0.9 0.9], 'EdgeColor', 'none');
        ylim(ax, [0 1.05]); set(ax, 'YTick', [], 'YColor', 'none');
        yyaxis(ax, 'left');
        plot(ax, we(in), Ds.qcm(in), '-', 'Color', col{3}, 'LineWidth', 1.2);
        plot(ax, we(in), Ds.qml(in), '--', 'Color', col{4}, 'LineWidth', 1.2);
        yline(ax, 1, ':', 'Color', col{1});
        yline(ax, Ds.qbest, '--', 'Color', [0 0 0], 'LineWidth', 0.8);
        for j = 1:numel(Ds.wn)
            if Ds.wn(j) > xs(1) && Ds.wn(j) < xs(2), xline(ax, Ds.wn(j), ':', 'Color', [0.3 0.3 0.3]); end
        end
        set(ax, 'YScale', 'log', 'YColor', 'k', 'Layer', 'top');
        yyaxis(ax, 'right'); xlim(ax, xs); yyaxis(ax, 'left'); xlim(ax, xs);
        xlabel(ax, '$\omega_e$ [rad/s]'); ylabel(ax, '$q_k / q$');
        local_axes_style(ax, fs); local_panel_letter(ax, 6, fs);
    end
    lg = legend(h(1:nmode+1), {'simulated', 'DP-E', 'ML-S', 'aCM'}, ...
        'Orientation', 'horizontal', 'NumColumns', 4);
    lg.Layout.Tile = 'south'; lg.Box = 'off'; lg.FontSize = fs;
    local_save(fig, 'S2_fig_adaptive', style, paper, dirs);
    close(fig);
    if style == "paper"
        cap = sprintf(['A $q_k$ per frequency line, two-peaked sea (median aCM record, %d of %d). ' ...
            '(a) Frequency spectrum: simulated, DP-E ($\\varepsilon_S = %.2f$), ML-S (%.2f) and ' ...
            'aCM (%.2f); dotted: the frequencies of (c), (d). (b) $q_k$ of aCM over its ' ...
            'starting $q$; shaded: simulated spectrum. (c), (d) Directional distribution per side ' ...
            'at the swell peak ($\\omega = %.2f$~rad/s) and the wind-sea peak ($%.2f$~rad/s).'], ...
            D.r, D.n, D.err(1), D.err(2), D.err(3), D.w(D.kpk(1)), D.w(D.kpk(end)));
        if has_short
            Ds = D.short;
            mk = strjoin(arrayfun(@(j) sprintf('%s at %.2f~rad/s', Ds.wn_name(j), Ds.wn(j)), ...
                find(Ds.wn < max(Ds.we)).', 'UniformOutput', false), ', ');
            cap = [cap(1:end-1) sprintf([' (e), (f) As (a), (b), against the encounter ' ...
                'frequency $\\omega_e$, for the unidirectional sea with $T_p = 5$~s at ' ...
                '$U = 10$~m/s (median aCM record %d of %d; $\\varepsilon_S$: DP-E %.2f, ML-S ' ...
                '%.2f, aCM %.2f, aML-S %.2f, best-E %.2f). Dashed black in (f): the best ' ...
                'single $q$. Dotted in (e), (f): wet bending frequencies, %s. Names as in ' ...
                'Table~\\ref{tab:strategies}.'], Ds.r, Ds.n, Ds.err, mk)];
        end
        local_write_figure_tex(dirs.paper, 'S2_fig_adaptive', cap, 'fig:adaptive');
    end
end

function local_fig_two_peaked(D9, D, paper, style, dirs)
    % REVISION 22: two-peaked sea in one figure. Row 1: (a)-(c) polar,
    % simulated, aCM and the best single q (median aCM record). Row 2: (d)
    % frequency spectrum (DP-E, ML-S, aCM; band: aCM over all records),
    % (e) q_k / q of aCM, (f), (g) directional distribution per side at the
    % swell and wind-sea peaks. D9: local_bimodal_data; D: local_adaptive_data.
    R = D9.R;
    St = R.truth.sdir_on_inverse_grid;
    clim_log = log10(max(St(:))) + [-paper.log_decades 0];
    wmax = local_energy_extent(R.inverse.omega_abs, St, R.inverse.beta_rad);
    % FIX 23: a 7 x 13 grid. Rows 1-3: three polar plots of 4 columns, the
    % colour bar in column 13 beside them only. Rows 4-5: (d) and (e), half
    % the width each. Rows 6-7: (f) and (g), half the width each.
    [fig, fs] = local_new_figure(paper, style, 1.0, 1.10, [60 60 1300 1400]);
    tl = tiledlayout(fig, 7, 12, 'TileSpacing', 'compact', 'Padding', 'tight');   % FIX 29: 12 columns; the colour bar belongs to panel (c)
    Sx = {St, local_spectrum(R, paper.main, paper.mode), local_spectrum(R, paper.main, paper.best)};
    ttl = ["simulated", "aCM", "best single $q$"];
    for j = 1:3
        ax = nexttile(tl, 4 * (j - 1) + 1, [3 4]);
        local_polar(ax, R.inverse.omega_abs, R.inverse.beta_deg, Sx{j}, clim_log, wmax, fs);
        local_label(ax, j, style, fs, ttl(j));
    end
    % FIX 29: the colour bar is attached to panel (c) itself ('eastoutside'),
    % so it and its labels stay inside the tile of (c) instead of a layout
    % tile at the edge of the figure, where the labels were cut off.
    cb = colorbar(ax, 'eastoutside');
    cb.TickLabelInterpreter = 'latex';
    cb.Label.String = '$\log_{10} S(\omega,\beta)$';
    cb.Label.Interpreter = 'latex';
    cb.FontSize = fs;
    col = {[0.85 0.33 0.10], [0.49 0.18 0.56], [0 0.45 0.74]};   % FIX 23: DP-E, ML-S, aCM as in Figs 8, 9
    lw = [1.3 1.1 1.3];
    w = D.w; pk = max(D.S1t); fl = 1e-3 * pk;
    sig = D.S1t > fl; xl = [w(find(sig, 1)), w(find(sig, 1, 'last'))];
    % (d) frequency spectrum
    ax = nexttile(tl, 3 * 12 + 1, [2 6]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    fill(ax, [D9.w; flipud(D9.w)], [max(min(D9.Sw, [], 2), fl); flipud(max(max(D9.Sw, [], 2), fl))], ...
        col{3}, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    h = gobjects(4, 1);
    h(1) = plot(ax, w, D.S1t, 'k-', 'LineWidth', 1.8);
    for i = 1:3, h(i+1) = plot(ax, w, max(D.S1{i}, fl), '-', 'Color', col{i}, 'LineWidth', lw(i)); end
    set(ax, 'YScale', 'log'); xlim(ax, xl); ylim(ax, [fl, 2 * pk]);
    xline(ax, w(D.kpk), ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    xlabel(ax, '$\omega$ [rad/s]', 'Interpreter', 'latex'); ylabel(ax, '$S(\omega)$', 'Interpreter', 'latex');
    local_axes_style(ax, fs); local_panel_letter(ax, 4, fs);
    % (e) q_k / q (only the lines inside the panel)
    ax = nexttile(tl, 3 * 12 + 7, [2 6]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    in = D.lines >= xl(1) & D.lines <= xl(2);
    S1l = interp1(w, D.S1t, D.lines, 'linear', 0);
    yyaxis(ax, 'right');
    area(ax, D.lines(in), S1l(in) / pk, 'FaceColor', [0.9 0.9 0.9], 'EdgeColor', 'none');
    ylim(ax, [0 1.05]); set(ax, 'YTick', [], 'YColor', 'none');
    yyaxis(ax, 'left');
    plot(ax, D.lines(in), D.qcm(in), '-', 'Color', col{3}, 'LineWidth', 1.2);
    yline(ax, 1, ':', 'Color', [0.3 0.3 0.3]);
    yline(ax, 0.1, '--', 'Color', [0.3 0.3 0.3]);   % FIX 23: lower limit of q_k / q*
    set(ax, 'YScale', 'log', 'YColor', 'k', 'Layer', 'top');
    yyaxis(ax, 'right'); xlim(ax, xl); yyaxis(ax, 'left'); xlim(ax, xl);
    xlabel(ax, '$\omega$ [rad/s]', 'Interpreter', 'latex'); ylabel(ax, '$q_k / q^\star$', 'Interpreter', 'latex');
    local_axes_style(ax, fs); local_panel_letter(ax, 5, fs);
    % (f), (g) directional distribution per side at the two peaks
    ytop = 0;   % FIX 23: common vertical scale for (f) and (g)
    for p = 1:numel(D.kpk)
        kk = D.kpk(p);
        ytop = max([ytop, max(local_side(D.St(kk, :), D.b)), ...
            reshape(cellfun(@(x) max(local_side(x(kk, :), D.b)), D.S), 1, [])]);
    end
    axd = gobjects(numel(D.kpk), 1);
    for p = 1:numel(D.kpk)
        kk = D.kpk(p);
        ax = nexttile(tl, 5 * 12 + 1 + 6 * (p - 1), [2 6]); hold(ax, 'on'); axd(p) = ax; grid(ax, 'on'); box(ax, 'on');
        [bm, y] = local_mirror(D.b, local_side(D.St(kk, :), D.b).', paper);
        plot(ax, bm, y, 'k-', 'LineWidth', 1.8);
        for i = 1:3
            [~, y] = local_mirror(D.b, local_side(D.S{i}(kk, :), D.b).', paper);
            plot(ax, bm, y, '-', 'Color', col{i}, 'LineWidth', lw(i));
        end
        local_dir_axis(ax, bm, paper);
        xticks(ax, 90:45:270); ylim(ax, [0, 1.1 * ytop]);   % FIX 23: wide panels, common scale
        xlabel(ax, '$\beta$ [deg]', 'Interpreter', 'latex'); ylabel(ax, '$S(\omega, \beta)$', 'Interpreter', 'latex');
        local_axes_style(ax, fs); local_panel_letter(ax, 5 + p, fs);
    end
    lg = legend(h, {'simulated', 'DP-E', 'ML-S', 'aCM'}, 'Orientation', 'horizontal', 'NumColumns', 4);
    lg.Layout.Tile = 'south'; lg.Box = 'off'; lg.FontSize = fs;
    local_save(fig, 'S2_fig_adaptive', style, paper, dirs);
    close(fig);
    if style == "paper"
        cap = sprintf(['Two-peaked sea, $U = 0$: wind sea ($T_p = 9$~s, $180^\\circ$, $s = 2$) and ' ...
            'swell ($T_p = 15$~s, $120^\\circ$, $s = 10$) with equal energy; median aCM record, %d of %d. ' ...
            '(a) Simulated; (b) aCM ($\\varepsilon_S = %.2f$) and (c) the best single $q$ (%.2f); ' ...
            'best single $q$: best-E (equal weights); polar form as in Fig.~\\ref{fig:why_smoothness}. ' ...
            'The lobes are mirrored about $180^\\circ$ and do not represent separately identified ' ...
            'port and starboard wave systems. (d) Frequency spectrum: simulated (black), DP-E (%.2f), ' ...
            'ML-S (%.2f) and aCM (%.2f), all for the record of (a)--(c); band: range of aCM over the %d ' ...
            'records; dotted: the frequencies of (f), (g). (e) $q_k$ of aCM relative to the pilot ' ...
            '$q^\\star$, same record; dashed: its lower limit 0.1; shaded: simulated frequency spectrum ' ...
            'scaled to a unit maximum (not on the $q$ axis). (f), (g) Directional distribution per side at ' ...
            'the swell peak ($\\omega = %.2f$~rad/s) and the wind-sea peak ($%.2f$~rad/s), same ' ...
            'vertical scale. $\\varepsilon_S$ of aCM over the records: median %.2f [%.2f, %.2f].'], ...
            D9.r, D9.n, D9.err(1), D9.err(2), D.err(1), D.err(2), D.err(3), D9.n, ...
            D.w(D.kpk(1)), D.w(D.kpk(end)), median(D9.err_all), min(D9.err_all), max(D9.err_all));
        local_write_figure_tex(dirs.paper, 'S2_fig_adaptive', cap, 'fig:adaptive');
    end
end

function D = local_tradeoff_data(C, ref, paper)
    % REVISION 19: one record (spread sea, T_p = 9 s, U = 0, SBE AR(2), the
    % median record with the paper rule) with q from the discrepancy
    % principle (equal weights), the likelihood (sampling-error weights) and
    % the best q.
    base = ref.spread_U(1);
    [D.id, D.r] = local_median_record(C, base, paper.main, paper.mode);
    D.n = local_n_records(C, base);
    D.R = local_load_case(C, D.id);
    % REVISION 20: the three rules and the best q
    D.modes = ["disc_equal", "ml_sampling", "adapt_cm", paper.best];
    nm = paper.main;
    D.S = arrayfun(@(m) local_spectrum(D.R, nm, m), D.modes, 'UniformOutput', false);
    % REVISION 21: raw (unclipped) estimates, for the panel with negative values
    D.Sraw = arrayfun(@(m) local_spectrum(D.R, nm, m, false), D.modes, 'UniformOutput', false);
    D.err = arrayfun(@(m) local_catalog_value(C, D.id, nm, m, 'SpectrumRelError'), D.modes);
    D.q = arrayfun(@(m) double(D.R.solvers.(char(nm)).noise_study.(char(m)).q), D.modes);
end

function local_fig_tradeoff(D, paper, style, dirs)
    % (a)-(d) polar: simulated, q by the discrepancy principle, by the
    % likelihood, best q; (e) frequency spectrum (log scale), (f) direction
    % at the spectral peak (per side, mirrored to 90-270 deg).
    R = D.R;
    St = double(R.truth.sdir_on_inverse_grid);
    w = double(R.inverse.omega_abs(:)); b = double(R.inverse.beta_deg(:));
    db = local_spacing(deg2rad(b));
    clim_log = log10(max(St(:))) + [-paper.log_decades 0];
    wmax = local_energy_extent(w, St, R.inverse.beta_rad);
    % REVISION 22: the polar row is dropped; the three line panels remain
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.36, [60 60 1400 500]);   % FIX 23: taller
    tl = tiledlayout(fig, 1, 10, 'TileSpacing', 'compact', 'Padding', 'tight');
    np = 0;
    col = {[0.85 0.33 0.10], [0.49 0.18 0.56], [0.00 0.45 0.74], [0.45 0.45 0.45]};
    ls = {'-', '-', '-', '--'};
    nm = {'DP-E', 'ML-S', 'aCM', 'best-E'};
    ne = numel(D.S);
    % frequency spectrum (REVISION 21: three panels in the second row)
    ax = nexttile(tl, [1 4]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    S1t = St * db; top = max(S1t); fl = top * 10^(-paper.slice_decades);
    cl = @(x) local_nan_below(x, fl);
    h = plot(ax, w, cl(S1t), 'k-', 'LineWidth', 1.8, 'DisplayName', 'simulated');
    for i = 1:ne
        h(end+1) = plot(ax, w, cl(D.S{i} * db), ls{i}, 'Color', col{i}, 'LineWidth', 1.2, ...
            'DisplayName', nm{i}); %#ok<AGROW>
    end
    uistack(h(1), 'top');
    k1 = find(S1t > fl, 1); k2 = find(S1t > fl, 1, 'last');
    xlim(ax, [w(max(1, k1 - 2)), w(min(numel(w), k2 + 2))]);
    set(ax, 'YScale', 'log'); ylim(ax, [fl, 3 * top]); local_log_ticks(ax, [fl, 3 * top]);
    xlabel(ax, '$\omega$ [rad/s]', 'Interpreter', 'latex'); ylabel(ax, '$S(\omega)$', 'Interpreter', 'latex');
    local_axes_style(ax, fs);
    local_label(ax, np + 1, style, fs, 'frequency spectrum');
    lg = legend(ax, h, 'Interpreter', 'latex', 'Orientation', 'horizontal', 'NumColumns', 5);
    lg.Layout.Tile = 'south'; lg.Box = 'off'; lg.FontSize = fs;
    % (g) direction at the spectral peak, per side
    [~, kp] = max(S1t);
    ax = nexttile(tl, [1 3]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    [bm, y] = local_mirror(b, local_side(St(kp, :), b).', paper);
    plot(ax, bm, y, 'k-', 'LineWidth', 1.8);
    ymax = max(y);
    for i = 1:ne
        [~, y] = local_mirror(b, local_side(D.S{i}(kp, :), b).', paper);
        plot(ax, bm, y, ls{i}, 'Color', col{i}, 'LineWidth', 1.2);
        ymax = max(ymax, max(y));
    end
    local_dir_axis(ax, bm, paper); ylim(ax, [0, 1.15 * ymax]);
    xticks(ax, 90:90:270);   % FIX 23: fewer heading ticks
    xlabel(ax, '$\beta$ [deg]', 'Interpreter', 'latex'); ylabel(ax, '$S(\omega_p, \beta)$', 'Interpreter', 'latex');
    local_axes_style(ax, fs);
    local_label(ax, np + 2, style, fs, 'direction at the peak');
    % (h) REVISION 21: raw (unclipped) frequency spectrum above the peak, linear
    % scale, so that negative values show; relative to the simulated peak
    ax = nexttile(tl, [1 3]); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    kt = find(w > 1.3 * w(kp) & w <= wmax);
    if numel(kt) < 2, kt = (kp:numel(w)).'; end
    plot(ax, w(kt), S1t(kt) / top, 'k-', 'LineWidth', 1.8);
    ylo = 0; yhi = max(S1t(kt)) / top;
    for i = 1:ne
        y = (D.Sraw{i}(kt, :) * db) / top;
        plot(ax, w(kt), y, ls{i}, 'Color', col{i}, 'LineWidth', 1.2);
        ylo = min(ylo, min(y)); yhi = max(yhi, max(y));
    end
    yline(ax, 0, 'k:', 'HandleVisibility', 'off');
    xlim(ax, w(kt([1 end])).'); ylim(ax, [ylo, yhi] + 0.08 * (yhi - ylo) * [-1 1]);
    xlabel(ax, '$\omega$ [rad/s]', 'Interpreter', 'latex');
    ylabel(ax, '$S(\omega) / \max S$', 'Interpreter', 'latex');
    local_axes_style(ax, fs);
    local_label(ax, np + 3, style, fs, 'raw tail');
    name = 'S2_fig_tradeoff';
    local_save(fig, name, style, paper, dirs);
    if style == "paper"
        cap = sprintf(['The strategies compared (SBE AR(1), spread sea, $T_p = 9$~s, $U = 0$, median ' ...
            'record %d of %d; $\\varepsilon_S$: DP-E %.2f, ML-S %.2f, aCM %.2f, best-E %.2f). ' ...
            '(a) Frequency spectrum (%d decades) and (b) directional distribution at the peak ' ...
            '($\\omega_p = %.2f$~rad/s), per side and mirrored about $180^\\circ$; both from the ' ...
            'directional estimate with negative values set to zero before integration. (c) Raw ' ...
            '(unclipped) frequency spectrum above the peak, divided by the simulated peak value; ' ...
            'dotted: zero. Names as in Table~\\ref{tab:strategies}.'], ...
            D.r, D.n, D.err(1), D.err(2), D.err(3), D.err(4), paper.slice_decades, w(kp));
        local_write_figure_tex(dirs.paper, name, cap, 'fig:tradeoff');
    end
    close(fig);
end

function D = local_noise_bounds_data(C, ref)
    % Spread sea, T_p = 9 s, U = 0, SBE AR(1): the record with the median
    % posterior coverage (discrepancy, equal weights).
    base = ref.spread_U(1);
    T = C(C.BaseID == base & C.Solver == "sbe_rw" & C.SelectionMode == "disc_equal", :);
    if isempty(T), error('No noise-study rows for %s (rerun Script 03, then 04).', base); end
    [~, o] = sort(T.Coverage2sd); k = o(ceil(numel(o) / 2));
    D.id = T.CaseID(k); D.n = height(T);
    tok = regexp(char(D.id), '_r(\d+)$', 'tokens', 'once'); D.r = str2double(tok{1});
    R = local_load_raw(C, D.id);                 % U = 0: lines = absolute grid
    E = R.solvers.sbe_rw.noise_study;
    D.w = double(R.inverse.omega_abs(:));
    db = local_spacing(double(R.inverse.beta_rad(:)));
    D.S1t = double(R.truth.sdir_on_inverse_grid) * db;
    D.e = {E.disc_equal, E.ml_sampling};   % REVISION 19: the paper rule in (b)
end

function local_fig_noise_bounds(D, paper, style, dirs)
    % (a) equal weights, (b) sampling-error weights, both at the exact
    % discrepancy q: estimate, posterior +-2 sd (shaded) and +-2 sd of the
    % sampling error propagated by Monte Carlo (dashed).
    [fig, fs] = local_new_figure(paper, style, 1.0, 0.38, [60 60 1200 460]);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'tight');
    % REVISION 19: only the energetic part (above 5 % of the peak), so the
    % bands are visible next to the error at the peak
    w = D.w; pk = max(D.S1t); sig = D.S1t > 0.05 * pk;
    k1 = max(1, find(sig, 1) - 2); k2 = min(numel(w), find(sig, 1, 'last') + 2);
    xl = [w(k1), w(k2)]; in = w >= xl(1) & w <= xl(2); wi = w(in);
    for p = 1:2
        e = D.e{p}; est = e.S1(in); sd = e.sd_int(in);
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        fill(ax, [wi; flipud(wi)], [est + 2 * sd; flipud(est - 2 * sd)], [0.85 0.33 0.10], ...
            'EdgeColor', 'none', 'FaceAlpha', 0.25);
        plot(ax, wi, D.S1t(in), 'k-', 'LineWidth', 1.6);
        plot(ax, wi, est, '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.1);
        if ~isempty(e.sd_mc)
            sm = e.sd_mc(in);
            plot(ax, wi, est + 2 * sm, '--', 'Color', [0 0.45 0.74], 'LineWidth', 1.3);
            plot(ax, wi, est - 2 * sm, '--', 'Color', [0 0.45 0.74], 'LineWidth', 1.3);
        end
        xlim(ax, xl); xlabel(ax, '$\omega$ [rad/s]'); ylabel(ax, '$S(\omega)$');
        local_axes_style(ax, fs); local_panel_letter(ax, p, fs);
    end
    local_save(fig, 'S2_fig_noise_bounds', style, paper, dirs);
    close(fig);
    if style == "paper"
        c = cellfun(@(e) [e.coverage, e.coverage_mc], D.e, 'UniformOutput', false);
        cap = sprintf(['Uncertainty bounds of the frequency spectrum, spread sea with ' ...
            '$T_p = 9$~s, $U = 0$, SBE AR(1), record %d (median coverage ' ...
            'of %d): simulated (black), estimate (orange), and $\\pm 2$ standard deviations from ' ...
            'the posterior of the filter (shaded) and from the sampling error propagated through ' ...
            'the estimator (dashed). (a) $q$ by the discrepancy principle, equal weights (coverage ' ...
            '%.0f\\,\\%% and %.0f\\,\\%%). (b) $q$ by the marginal likelihood, sampling-error ' ...
            'weights (%.0f\\,\\%% and %.0f\\,\\%%). Coverage: fraction of the ' ...
            'lines with energy on which the simulated spectrum lies inside the band. Shown: the ' ...
            'frequencies with more than 5\\,\\%% of the peak value.'], ...
            D.r, D.n, 100 * c{1}(1), 100 * c{1}(2), 100 * c{2}(1), 100 * c{2}(2));
        local_write_figure_tex(dirs.paper, 'S2_fig_noise_bounds', cap, 'fig:noise_bounds');
    end
end

%% ========================================================================
% Figure helpers
% ========================================================================
function [fig, fs] = local_new_figure(paper, style, width_frac, aspect, px)
    % paper: final printed size (cm) and 9-pt text; working: screen size.
    if style == "paper"
        w = paper.width_cm * width_frac;
        fig = figure('Visible', paper.visible, 'Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 w w * aspect]);
        fs = paper.font_pt;
    else
        fig = figure('Visible', paper.visible, 'Color', 'w', 'Position', px);
        fs = paper.working_font;
    end
    set(fig, 'DefaultAxesTickLabelInterpreter', 'latex', 'DefaultTextInterpreter', 'latex', ...
        'DefaultLegendInterpreter', 'latex');
end

function local_panel_letter(ax, k, fs)
    text(ax, 0.01, 0.985, sprintf('(%s)', char('a' + k - 1)), 'Units', 'normalized', ...
        'Interpreter', 'latex', 'FontSize', fs, 'VerticalAlignment', 'top', ...
        'HorizontalAlignment', 'left', 'BackgroundColor', 'w', 'Margin', 1);
end

function local_axes_style(ax, fs)
    set(ax, 'FontSize', fs, 'TickLabelInterpreter', 'latex', 'LineWidth', 0.5);
end

function cb = local_add_colorbar(ax, fs)
    cb = colorbar(ax);
    cb.Layout.Tile = 'east';
    cb.TickLabelInterpreter = 'latex';
    cb.Label.String = '$\log_{10} S(\omega,\beta)$';
    cb.Label.Interpreter = 'latex';
    cb.FontSize = fs;
end

function local_save(fig, name, style, paper, dirs)
    if style == "paper"
        exportgraphics(fig, fullfile(dirs.paper, [name '.pdf']), 'ContentType', 'vector');
        exportgraphics(fig, fullfile(dirs.paper, [name '.png']), 'Resolution', paper.resolution);
    else
        exportgraphics(fig, fullfile(dirs.working, [name '.png']), 'Resolution', 150);
        savefig(fig, fullfile(dirs.working, [name '.fig']));
    end
    fprintf('  saved %s (%s)\n', name, style);
end

function local_write_figure_tex(folder, name, caption, label, width_frac)
    % The complete figure environment, ready for \input. width_frac must be
    % the width the figure was drawn at, so the 9-pt text is not rescaled.
    if nargin < 5, width_frac = 1; end
    fid = fopen(fullfile(folder, [name '.tex']), 'w');
    c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_05_build_manuscript_outputs.m\n');
    fprintf(fid, '%% Numbers in the caption come from the results; edit the wording freely.\n');
    fprintf(fid, '\\begin{figure}[pos=!htbp]\n  \\centering\n');   % cas-sc reads the placement only as pos=...; a bare [htbp] can leave figures unplaced
    if width_frac == 1
        fprintf(fid, '  \\includegraphics[width=\\textwidth]{%s}\n', name);
    else
        fprintf(fid, '  \\includegraphics[width=%g\\textwidth]{%s}\n', width_frac, name);
    end
    fprintf(fid, '  \\caption{%s}\n', caption);
    fprintf(fid, '  \\label{%s}\n\\end{figure}\n', label);
end

function U = local_posterior(R, nm, mode)
    % REVISION 19: posterior sd of the estimate at the q of the selected rule.
    % Discrepancy: stored by Script 03. Noise-study rules: one filter run on
    % the stored A_k, b_k with that rule's q and weights (sigma^2 profiled).
    nm = char(nm); mode = char(mode);
    if strcmp(mode, 'discrepancy')
        U = R.solvers.(nm).discrepancy.uncertainty; return;
    end
    if startsWith(mode, 'adapt')               % REVISION 20: q_k per line
        U = adaptive_posterior(R, nm, mode); return;
    end
    e = R.solvers.(nm).noise_study.(mode);
    Strue = double(R.truth.sdir_on_inverse_grid);
    A = R.inverse.Acell; b = R.inverse.bcell; o = R.solver_opts;
    if strcmp(nm, 'sbe_rw')
        st = prepare_sbe_rw_setup(A, b, Strue, R.case.solver.sbe_rw_a, o);
    else
        st = prepare_sbe_ar2_setup(A, b, Strue, R.case.solver.sbe_ar2_a1, R.case.solver.sbe_ar2_a2, o);
    end
    if strcmp(char(e.weighting), 'sampling')
        v = R.noise_study.(nm).v;
        for k = 1:numel(b), st.Rk_cell{k} = (v(k) / mean(v)) * eye(numel(b{k})); end
    end
    if strcmp(nm, 'sbe_rw')
        [~, x, ~, parts, P] = run_sbe_directional_rw_precomputed(st, e.q, false);
    else
        [x, ~, parts, P] = run_sbe_directional_ar2_precomputed(st, e.q, false);
    end
    [~, s2] = profiled_loglik(parts);
    [K, Nb] = size(x);
    w = local_beta_weights(double(R.inverse.beta_rad(:)));
    U = struct('sd', zeros(K, Nb), 'sd_integrated', zeros(K, 1), ...
        'coverage_2sd', e.coverage, 'sigma2', s2);
    for k = 1:K
        Pk = s2 * real(P(:,:,k));
        U.sd(k,:) = sqrt(max(diag(Pk), 0)).';
        U.sd_integrated(k) = sqrt(max(w(:).' * Pk * w(:), 0));
    end
end

function [bm, Ym] = local_mirror(b, Y, paper)
    % REVISION 19: per-side values on 90..180 deg shown over 90..270 deg (the
    % mirror image: port and starboard are not identifiable), so that a peak
    % at 180 deg sits in the middle of the axis. Y: columns over b, or a vector.
    b = double(b(:));
    if ~paper.dir_mirror || numel(b) < 2 || abs(b(end) - 180) > 1e-9
        bm = b; Ym = Y; return;
    end
    bm = [b; 360 - b(end-1:-1:1)];
    if isvector(Y) && numel(Y) == numel(b)
        y = Y(:); Ym = [y; y(end-1:-1:1)];
        if isrow(Y), Ym = Ym.'; end
    else
        Ym = [Y, Y(:, end-1:-1:1)];
    end
end

function local_dir_axis(ax, b, paper)
    % heading axis for per-side directional plots
    if paper.dir_mirror && max(b) > 180
        xlim(ax, [90 270]); xticks(ax, 90:45:270);
    else
        xlim(ax, [min(b) max(b)]); xticks(ax, 90:30:180);
    end
    xtickangle(ax, 0);
end

function cap = local_rule_text(cap, paper)
    % REVISION 19: the rule named in the caption of the case-study figures
    cap = strrep(cap, 'the discrepancy principle', paper.rule_text);
    cap = strrep(cap, 'the discrepancy principle', paper.rule_text);
    % REVISION 22: every case-study caption states the estimator and the rule
    if ~contains(cap, 'aCM')
        cap = [cap ' SBE: AR(1), $q_k$ per line by covariance matching (aCM).'];
    end
    if paper.dir_mirror
        cap = strrep(cap, 'directional distribution per side', ...
            'directional distribution per side (shown over $90$--$270^\circ$: the two halves are mirror images)');
        cap = strrep(cap, 'directional distribution at the spectral peak', ...
            'directional distribution at the spectral peak (shown over $90$--$270^\circ$: the two halves are mirror images)');
    end
end

function m = local_mode_of(solver, mode)
    % LS: no parameter. Tikhonov: no noise study, so its counterpart rule
    % (REVISION 19): q-rules -> discrepancy, best q -> oracle.
    m = string(mode);
    if string(solver) == "ls", m = "direct"; return; end
    % REVISION 20: no adaptive q_k for AR(2): fall back to the discrepancy principle
    if string(solver) == "sbe_ar2" && startsWith(m, "adapt"), m = "disc_equal"; end
    if ~startsWith(string(solver), "sbe") && ~any(m == ["discrepancy", "oracle", "heuristic"])
        if startsWith(m, "best"), m = "oracle"; else, m = "discrepancy"; end
    end
end

function s = local_num(x)
    if ~isfinite(x)
        s = '--';
    elseif x >= 100
        e = floor(log10(x));
        s = sprintf('%.0f\\times 10^{%d}', x / 10^e, e);
    else
        s = sprintf('%.2f', x);
    end
end

function s = local_label_tex(label)
    s = char(label);
end

function R = local_load_case(C, id)
    % Result of one case, in the ABSOLUTE frequency domain.
    R = [];
    k = find(C.CaseID == id, 1);
    if isempty(k)
        warning('Case not in the Script 04 catalog: %s', id);
        return;
    end
    L = load(char(C.ResultFile(k)), 'result');
    R = L.result;
    if isfield(R, 'absolute') && isfield(R.absolute, 'identity') && ~R.absolute.identity
        A = R.absolute;
        mp = @(E) map_encounter_to_absolute(E, A.lines, A.a, A.omega);
        R.truth.sdir_on_inverse_grid = A.Strue;
        R.inverse.omega_abs = A.omega;
        names = fieldnames(R.solvers);
        for i = 1:numel(names)
            Sv = R.solvers.(names{i});
            if isfield(Sv, 'shat') && ~isempty(Sv.shat), Sv.shat = mp(Sv.shat); end
            for f = {'oracle', 'discrepancy', 'gcv', 'ml'}
                if isfield(Sv, f{1}) && isfield(Sv.(f{1}), 'shat')
                    Sv.(f{1}).shat = mp(Sv.(f{1}).shat);
                end
            end
            if isfield(Sv, 'noise_study')              % REVISION 18
                for f = fieldnames(Sv.noise_study).'
                    Sv.noise_study.(f{1}).shat = mp(Sv.noise_study.(f{1}).shat);
                end
            end
            R.solvers.(names{i}) = Sv;
        end
    end
end

function Shat = local_spectrum(R, solver, mode, clip)
    % REVISION 21: clip = false returns the raw estimate (negative values kept)
    if nargin < 4, clip = true; end
    Sv = R.solvers.(char(solver));
    mode = local_mode_of(solver, mode);
    if string(solver) == "ls" || string(mode) == "direct"
        Shat = max(double(Sv.shat), 0);
        return;
    end
    switch char(mode)
        case 'discrepancy', Shat = Sv.discrepancy.shat;
        case 'oracle',      Shat = Sv.oracle.shat;
        otherwise
            if isfield(Sv, 'noise_study') && isfield(Sv.noise_study, char(mode))
                Shat = Sv.noise_study.(char(mode)).shat;   % REVISION 18
            else
                error('Unsupported selection mode: %s', mode);
            end
    end
    Shat = double(Shat);
    if clip, Shat = max(Shat, 0); end
end

function [id, r] = local_median_record(C, base, solver, mode)
    % The record whose error is the median over all records of a base case.
    T = C(C.BaseID == base & C.Solver == solver & C.SelectionMode == mode, :);
    if isempty(T)
        error('No records for %s (%s, %s).', base, solver, mode);
    end
    [~, o] = sort(T.SpectrumRelError);
    k = o(ceil(numel(o) / 2));
    id = T.CaseID(k);
    tok = regexp(char(id), '_r(\d+)$', 'tokens', 'once');
    r = str2double(tok{1});
end

function n = local_n_records(C, base)
    n = numel(unique(C.CaseID(C.BaseID == base)));
end

function s = local_err_note(C, id, solver, mode)
    e = local_catalog_value(C, string(id), solver, mode, 'SpectrumRelError');
    h = local_catalog_value(C, string(id), solver, mode, 'HsRelError');
    if e > 10
        s = sprintf('$\\varepsilon_S = %.0e$', e);
    else
        s = sprintf('$\\varepsilon_S = %.2f$, $\\varepsilon_{H_s} = %.2f$', e, h);
    end
end

function Sside = local_side(Sf, beta_deg)
    % Folded f(beta) = S(beta) + S(360-beta) to the per-side spectrum.
    b = double(beta_deg(:)).';
    Sside = double(Sf) / 2;
    i180 = abs(b - 180) < 1e-9;
    Sside(:, i180) = double(Sf(:, i180));
end

function local_write_table_s4_tex(K, mode, file, paper)
    % One row per sea state, speed and prior order; median [min, max] over the
    % records. Mean-direction error only for spread seas (unidirectional seas
    % are estimated on their single, known heading).
    fid = fopen(file, 'w');
    c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_05_build_manuscript_outputs.m\n');
    fprintf(fid, ['%% median [min, max] over the records; q by %s (%s); ' ...
        '"best q": median error with the best q (%s)\n'], paper.rule_text, mode, paper.best);
    D = K(K.SelectionMode == mode, :);
    two = numel(unique(string(D.Solver))) > 1;      % REVISION 20: Prior column only for two orders
    if two
        fprintf(fid, '\\begin{tabular}{llrl ccccc}\n\\toprule\n');
        fprintf(fid, 'Sea & $T_p$ [s] & $U$ [m/s] & Prior');
    else
        fprintf(fid, '\\begin{tabular}{llr ccccc}\n\\toprule\n');
        fprintf(fid, 'Sea & $T_p$ [s] & $U$ [m/s]');
    end
    fprintf(fid, [' & $\\varepsilon_S$ & ' ...
        '$\\varepsilon_S$, best $q$ & $\\varepsilon_{H_s}$ & $\\varepsilon_{T_p}$ & ' ...
        '$|\\Delta\\bar\\beta|$ [$^\\circ$] \\\\\n\\midrule\n']);
    keys = unique(D(:, {'SeaType', 'Tp', 'U'}), 'stable');
    last = "";
    plab = struct('sbe_rw', 'AR(1)', 'sbe_ar2', 'AR(2)');
    for i = 1:height(keys)
        sea = string(keys.SeaType(i)); lab = "";
        if sea ~= last
            if sea == "single", lab = "unidirectional"; else, lab = "spread"; end
            if last ~= "", fprintf(fid, '\\midrule\n'); end
            last = sea;
        end
        first = true;
        for nm = ["sbe_rw", "sbe_ar2"]
            m = D.SeaType == keys.SeaType(i) & D.Tp == keys.Tp(i) & D.U == keys.U(i) & D.Solver == nm;
            if ~any(m), continue; end
            d = D(find(m, 1), :);
            o = K.SelectionMode == paper.best & K.SeaType == keys.SeaType(i) & ...
                K.Tp == keys.Tp(i) & K.U == keys.U(i) & K.Solver == nm;
            ob = NaN; if any(o), ob = K.SpectrumRelErrorMedian(find(o, 1)); end
            if first
                fprintf(fid, '%s & %g & %g', lab, keys.Tp(i), keys.U(i)); first = false; lab = "";
            else
                fprintf(fid, ' & & ');
            end
            if two, fprintf(fid, ' & %s', plab.(char(nm))); end
            fprintf(fid, ' & %s & %.2f & %s & %s', ...
                local_mmm(d, "SpectrumRelError", '%.2f'), ob, ...
                local_mmm(d, "HsRelError", '%.2f'), local_mmm(d, "TpRelError", '%.2f'));
            if sea == "single"
                fprintf(fid, ' & -- \\\\\n');
            else
                fprintf(fid, ' & %s \\\\\n', local_mmm(d, "DirErrDeg", '%.1f'));
            end
        end
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
end

function s = local_mmm(d, v, fmt)
    s = sprintf([fmt ' [' fmt ', ' fmt ']'], d.(v + "Median"), d.(v + "Min"), d.(v + "Max"));
end

function v = local_catalog_value(C, id, solver, mode, field)
    k = find(C.CaseID == id & C.Solver == solver & C.SelectionMode == mode, 1);
    if isempty(k), v = NaN; else, v = C.(field)(k); end
end

function w = local_energy_extent(omega, S, beta_rad)
    % Frequency below which 99.5 % of the energy lies, plus 15 %.
    omega = double(omega(:));
    if numel(beta_rad) > 1
        db = local_spacing(beta_rad);
        S1 = double(S) * db(:);
    else
        S1 = double(S(:, 1));
    end
    E = cumsum(max(S1, 0) .* local_spacing(omega));
    k = find(E >= 0.995 * E(end), 1);
    w = min(1.15 * omega(k), omega(end));
end

function local_polar(ax, omega, beta_deg, Sf, clim_log, wmax, font_size, x0)
    % x0 (REVISION 21, optional): horizontal offset, to draw several polar
    % plots side by side in one axes; the caller then sets the limits.
    if nargin < 8, x0 = []; end
    sx = 0; if ~isempty(x0), sx = x0; end
    % Polar plot of a folded spectrum f(beta) = S(beta) + S(360-beta),
    % beta in [beta_min, 180]. Shown per side (f/2; 180 deg is its own
    % mirror and holds S(180) once) and mirrored to 180..360-beta_min, so
    % the plot is the symmetric head-to-beam half plane.
    omega = double(omega(:));
    b = double(beta_deg(:)).';
    Sf = double(Sf);
    side = Sf / 2;
    i180 = abs(b - 180) < 1e-9;
    side(:, i180) = Sf(:, i180);
    lo = find(b < 180 - 1e-9);
    bf = [b, 360 - b(fliplr(lo))];
    Sfull = [side, side(:, fliplr(lo))];
    keep = omega <= wmax;
    omega = omega(keep); Sfull = Sfull(keep, :);
    [B, O] = meshgrid(deg2rad(bf), omega);
    X = O .* cos(B) + sx; Y = O .* sin(B);
    Z = log10(max(Sfull, 10^clim_log(1)));
    pcolor(ax, X, Y, Z); shading(ax, 'interp'); axis(ax, 'equal'); hold(ax, 'on');
    clim(ax, clim_log); colormap(ax, parula);
    th = linspace(deg2rad(min(bf)), deg2rad(max(bf)), 300);
    rt = local_nice_rings(wmax);
    for r = rt
        plot(ax, sx + r * cos(th), r * sin(th), 'k:', 'LineWidth', 0.5);
        text(ax, sx + r * cos(deg2rad(112.5)), r * sin(deg2rad(112.5)), sprintf('$%.1f$', r), ...
            'Interpreter', 'latex', 'FontSize', max(font_size - 3, 6), ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom');
    end
    for bb = 90:45:270
        t = deg2rad(bb);
        plot(ax, sx + [0, wmax * cos(t)], [0, wmax * sin(t)], 'k:', 'LineWidth', 0.5);
        text(ax, sx + 1.10 * wmax * cos(t), 1.10 * wmax * sin(t), sprintf('$%d^\\circ$', bb), ...
            'Interpreter', 'latex', 'FontSize', max(font_size - 2, 7), ...
            'HorizontalAlignment', 'center');
    end
    if isempty(x0)
        xlim(ax, [-1.2 * wmax, 0.15 * wmax]); ylim(ax, [-1.2 * wmax, 1.2 * wmax]);
        axis(ax, 'off');
    end
end

function r = local_nice_rings(wmax)
    steps = [0.25 0.5 1 2];
    s = steps(find(wmax ./ steps <= 4, 1));
    if isempty(s), s = 2; end
    r = s:s:wmax;
end

function local_save_figure(fig, folder, basename, s)
    if s.save_png
        exportgraphics(fig, fullfile(folder, basename + ".png"), 'Resolution', s.resolution);
    end
    if s.save_pdf
        exportgraphics(fig, fullfile(folder, basename + ".pdf"), 'ContentType', 'vector');
    end
    if s.save_fig
        savefig(fig, fullfile(folder, basename + ".fig"));
    end
    fprintf('  saved %s\n', basename);
end

function dx = local_spacing(x)
    x = double(x(:));
    if numel(x) == 1, dx = 1; return; end
    e = zeros(numel(x) + 1, 1);
    e(2:end-1) = 0.5 * (x(1:end-1) + x(2:end));
    e(1) = x(1) - 0.5 * (x(2) - x(1));
    e(end) = x(end) + 0.5 * (x(end) - x(end-1));
    dx = diff(e);
end
