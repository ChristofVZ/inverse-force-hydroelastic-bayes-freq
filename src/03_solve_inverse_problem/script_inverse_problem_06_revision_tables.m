% ==========================================================================
% Pipeline 3 — Step 06 (REVISION 15)
%
% File:
%   script_inverse_problem_06_revision_tables.m
%
% Purpose:
%   The tables of the paper, from the Script 04 catalog and the saved
%   results. Every output name starts with its section. Errors are the
%   median [min, max] over the records of a setting (10 by default), with
%   q chosen by the discrepancy principle unless the table varies the rule.
%
%   S0_table_variables       all variables, grouped by stage, baseline and values
%   S0_table_studies         the studies: objective, varied, held fixed, counts
%   S2_table_equivalence     Tik vs SBE difference at the selected lambda, per study
%   S2_table_equivalence_by_lambda (+ figures/S2_fig_equivalence.png) per lambda
%   S3_table_prior.tex       rho, mu and heading grid in one table (paper)
%   S3_table_rho             prior correlation rho (unidirectional, spread)
%   S3_table_mu              heading smoothing mu
%   S3_table_grid            heading grid 5/10/15 deg
%   S3_table_selection       error with each rule / best-q error, over S4
%                            (reviewer R1.5, R2.M5)
%   S4_table_negativity      negative part of the raw estimates (R1.3, R2.M4)
%   S5_table_robustness.tex  record length, noise, model error, modes (paper)
%   S5_table_segments        Welch record length
%   S5_table_noise           sensor noise           (R2.M7)
%   S5_table_model_error     inverse-model error    (R2.M7)
%   S5_table_modes           number of modes
%
% Run order: after Script 04.
% Output: diagnostics/03_solve_inverse_problem/manuscript/tables (as Script 05)
% ==========================================================================

clearvars; close all; clc;

%% Locate repository root
% The folder of THIS script (not the file active in the editor, which can
% belong to another copy of the project).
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

data_inverse = fullfile(repo_root, 'data', '03_solve_inverse_problem');
catalog_file = fullfile(data_inverse, ...
    'data_inverse_problem_04_results_catalog_default.mat');
manuscript_root = fullfile(repo_root, 'diagnostics', '03_solve_inverse_problem', 'manuscript');
table_dir = fullfile(manuscript_root, 'tables');
fig_dir = fullfile(manuscript_root, 'figures');
for d = {table_dir, fig_dir}
    if ~isfolder(d{1}), mkdir(d{1}); end
end

S = load(catalog_file, 'solver_catalog');
C = S.solver_catalog;
C.CaseID = string(C.CaseID);
C.Solver = string(C.Solver);
C.SelectionMode = string(C.SelectionMode);
C.StudyTags = string(C.StudyTags);
if ~ismember('BaseID', C.Properties.VariableNames)
    C.BaseID = regexprep(C.CaseID, '_r\d+$', '');
end
C.BaseID = string(C.BaseID);
sbe = ["sbe_rw", "sbe_ar2"];
% REVISION 20: the case-study tables use covariance matching (q_k per line,
% from the discrepancy q, equal weights; SBE AR(1) only) and the refined
% best q (Script 03 noise study). The prior table also gives the best-q
% error of AR(2); the other case-study tables report AR(1).
rule = "adapt_cm"; best = "best_equal";
modes = [rule, best];

%% EQ - equivalence over every case and every lambda
% The maximum stored per case (Script 03) mixes in the extreme ends of the
% sweep (lambda down to 1e-24, i.e. q = 1e24), where double precision fails
% for both methods. Recompute the difference at every lambda from the saved
% solutions, and report it at the selected and best lambda and within
% +-3 decades of the best lambda.
local_equivalence_by_lambda(C, data_inverse, table_dir, fig_dir);

%% S0 - the variables and the studies
local_write_variables_tex(fullfile(table_dir, 'S0_table_variables.tex'));
local_write_studies(C, table_dir);

%% HP - hyperparameters
writetable(local_summary(C(contains(C.StudyTags, "HP_rho"), :), ["SeaType", "Rho"], sbe, modes), ...
    fullfile(table_dir, 'S3_table_rho.csv'));
writetable(local_summary(C(contains(C.StudyTags, "HP_mu"), :), "MuBeta", sbe, modes), ...
    fullfile(table_dir, 'S3_table_mu.csv'));
writetable(local_summary(C(contains(C.StudyTags, "HP_grid"), :), "Nbeta", sbe, modes), ...
    fullfile(table_dir, 'S3_table_grid.csv'));

% choice of q: error with each rule divided by the best-q error, per record
SSc = C(contains(C.StudyTags, "SS_") & ismember(C.Solver, sbe), :);
O = SSc(SSc.SelectionMode == best, {'CaseID', 'Solver', 'SpectrumRelError'});
O.Properties.VariableNames{'SpectrumRelError'} = 'ErrBest';
rowsT = table();
% REVISION 19: the 2 x 2 of the noise study (rule x noise model), exact q
for rl_ = ["disc_equal", "disc_sampling", "ml_equal", "ml_sampling"]
    D = SSc(SSc.SelectionMode == rl_, :);
    D = innerjoin(D, O, 'Keys', {'CaseID', 'Solver'});
    D.Ratio = D.SpectrumRelError ./ D.ErrBest;
    [g, K] = findgroups(D(:, {'SeaType', 'Solver'}));
    K.Rule = repmat(rl_, height(K), 1);
    K.N = splitapply(@numel, D.Ratio, g);
    K.RatioMedian = splitapply(@median, D.Ratio, g);
    K.RatioMin = splitapply(@min, D.Ratio, g);
    K.RatioMax = splitapply(@max, D.Ratio, g);
    K.ErrMedian = splitapply(@median, D.SpectrumRelError, g);
    K.ErrBestMedian = splitapply(@median, D.ErrBest, g);
    K.FractionAbove1p5 = splitapply(@(x) mean(x > 1.5), D.Ratio, g);
    rowsT = [rowsT; K]; %#ok<AGROW>
end
writetable(rowsT, fullfile(table_dir, 'S3_table_selection.csv'));
disp(rowsT);
local_write_selection_tex(rowsT, fullfile(table_dir, 'S3_table_selection.tex'));

% S3 combined table: rho, mu and heading grid in one LaTeX table
HP = @(tag) C(contains(C.StudyTags, tag), :);
Hr = HP("HP_rho");
B3 = { ...
    'Autoregressive coefficient $\rho$, unidirectional sea', Hr(Hr.SeaType == "single", :), "Rho", ...
        @(v) sprintf('$\\rho = %g$', v), 0.95, []; ...
    'Autoregressive coefficient $\rho$, spread sea', Hr(Hr.SeaType == "spread", :), "Rho", ...
        @(v) sprintf('$\\rho = %g$', v), 0.95, []; ...
    'Heading smoothing $\mu$, spread sea', HP("HP_mu"), "MuBeta", ...
        @(v) sprintf('$\\mu = %g$', v), 1, 0; ...
    'Heading grid, spread sea', HP("HP_grid"), "Nbeta", ...
        @(v) sprintf('$\\Delta\\beta = %g^\\circ$ ($N_\\beta = %d$)', 90 / (v - 1), v), 19, []};
local_write_blocks_tex(B3, sbe, fullfile(table_dir, 'S3_table_prior.tex'), rule, best, "prior");



%% RB - robustness
writetable(local_summary(C(contains(C.StudyTags, "RB_segments"), :), "NAverages", sbe, modes), ...
    fullfile(table_dir, 'S5_table_segments.csv'));
writetable(local_summary(C(contains(C.StudyTags, "RB_noise"), :), "SNRdB", sbe, modes), ...
    fullfile(table_dir, 'S5_table_noise.csv'));
writetable(local_summary(C(contains(C.StudyTags, "RB_model_error"), :), "BaseID", sbe, modes), ...
    fullfile(table_dir, 'S5_table_model_error.csv'));
writetable(local_summary(C(contains(C.StudyTags, "RB_modes"), :), "Nm", sbe, modes), ...
    fullfile(table_dir, 'S5_table_modes.csv'));

% S5 combined table: record length, model error and modes. Sensor noise is
% left out (REVISION 17): with the SNR defined over the sampled band it has no
% visible effect; it is reported in the text only (S5_table_noise.csv).
RB = @(tag) C(contains(C.StudyTags, tag), :);
B5 = { ...
    'Record length', RB("RB_segments"), "NAverages", ...
        @(v) sprintf('$N_s = %d$', v), 100, 5; ...
    % REVISION 22: the model-error rows are in Fig. fig:model_error only
    'Modes, $U = 0$', RB("RB_modes"), "Nm", @(v) sprintf('$N_m = %d$', v), 8, 2; ...
    'Modes, $U = 10$~m/s', RB("RB_u10_modes"), "Nm", @(v) sprintf('$N_m = %d$', v), 8, 2};
local_write_blocks_tex(B5, sbe, fullfile(table_dir, 'S5_table_robustness.tex'), rule, best, "side");   % FIX 25: blocks side by side

% Why can a model error lower the error? Signed bias of the estimated energy
% (Hs_est / Hs_true - 1) next to eps_S, per model-error setting.
for tg = ["RB_model_error", "RB_tp05_model_error"]      % T_p = 9 s, 5 s
ME = C(contains(C.StudyTags, tg), :);
if isempty(ME), continue; end
ME = ME(ismember(ME.Solver, sbe) & ismember(ME.SelectionMode, modes), :);
ME.HsBias = ME.HsEstimate ./ ME.HsTrue - 1;
ME.Label = arrayfun(@(v) string(local_model_error_label(v)), string(ME.BaseID));
[g, KB] = findgroups(ME(:, {'Label', 'Solver', 'SelectionMode'}));
KB.N = splitapply(@numel, ME.HsBias, g);
KB.HsBiasMedian = splitapply(@median, ME.HsBias, g);
KB.ErrMedian = splitapply(@median, ME.SpectrumRelError, g);
KB = KB(:, {'Label', 'Solver', 'SelectionMode', 'N', 'HsBiasMedian', 'ErrMedian'});
KB = sortrows(KB, {'SelectionMode', 'Solver', 'Label'});
sfx = ''; if tg ~= "RB_model_error", sfx = '_Tp05'; end
writetable(KB, fullfile(table_dir, ['S5_table_model_error_bias' sfx '.csv']));
fprintf('\nModel error (%s): signed Hs bias (Hs_est/Hs_true - 1) and eps_S, median over records\n', tg);
disp(KB);
end

%% Negativity of the raw estimates (section SS; REVISION 20: three rules, AR(1))
NG = C(contains(C.StudyTags, "SS_") & C.Solver == "sbe_rw" & ...
    ismember(C.SelectionMode, ["disc_equal", "ml_sampling", "adapt_cm"]), :);
[g, K] = findgroups(NG(:, {'SeaType', 'Tp', 'U', 'SelectionMode'}));
K.N = splitapply(@numel, NG.NegativeEnergyRatio, g);
K.NegEnergyMedian = splitapply(@median, NG.NegativeEnergyRatio, g);
K.ErrRawMedian = splitapply(@median, NG.SpectrumRelErrorRaw, g);
K.ErrProjectedMedian = splitapply(@median, NG.SpectrumRelError, g);
writetable(K, fullfile(table_dir, 'S4_table_negativity.csv'));
local_write_negativity_tex(K, fullfile(table_dir, 'S4_table_negativity.tex'));

%% NS - noise model x rule study, SBE AR(1) (REVISION 18; Script 03 result.noise_study)
% Part A, representative seas: S2_table_noise_rule (2 x 2 + best q),
%   S2_table_noise_bounds (coverage), S2_table_adaptive (adaptive q_k).
% Part B, every case: S5_table_rules_all (error / best-q error, per sea type).
% SBE AR(1): tables as named; SBE AR(2): the same with suffix _ar2 (no adaptive q_k).
for ns_solver = ["sbe_rw", "sbe_ar2"]
    NS = C(C.Solver == ns_solver & ismember(C.SelectionMode, ["disc_equal", "disc_sampling", ...
        "ml_equal", "ml_sampling", "best_equal", "best_sampling", "adapt_cm", "adapt_ml", "adapt_cm_prof"]), :);
    % FIX 24: leave out the classical-prior check (EQ_ only: rho = 1, mu = 0),
    % which is not a study of the paper, as in local_equivalence_by_lambda:
    % 61 settings, 610 records.
    NS = NS(~contains(NS.StudyTags, "EQ_") | contains(NS.StudyTags, ["HP_", "SS_", "RB_", "BM_"]), :);
    if isempty(NS)
        warning('No noise-study rows for %s (rerun Script 03 with cfg.noise_study.enable, then 04).', ns_solver);
    else
        local_noise_tables(NS, table_dir, ifelse_str(ns_solver == "sbe_ar2", '_ar2', ''));
    end
end

fprintf('\nTables written to %s\n', table_dir);

%% Local helpers
function local_noise_tables(NS, table_dir, sfx)
    has_adapt = any(NS.SelectionMode == "adapt_cm");
    % Representative seas (part A): base case found by prefix; BM by its tag.
    seas = {'SS_Tp05_U000_spread', '$T_p = 5$~s, spread'; ...
            'SS_Tp09_U000_spread', '$T_p = 9$~s, spread'; ...
            'SS_Tp15_U000_spread', '$T_p = 15$~s, spread'; ...
            'BM', 'two-peaked'; ...
            'SS_Tp09_U000_single', '$T_p = 9$~s, unidirectional'};
    base = strings(size(seas, 1), 1);
    for i = 1:size(seas, 1)
        if strcmp(seas{i, 1}, 'BM')
            b = unique(NS.BaseID(contains(NS.StudyTags, "BM_bimodal")));
        else
            b = unique(NS.BaseID(startsWith(NS.BaseID, seas{i, 1}) & contains(NS.StudyTags, "SS_")));
            if isempty(b), b = unique(NS.BaseID(startsWith(NS.BaseID, seas{i, 1}))); end
        end
        if isempty(b), continue; end
        if numel(b) > 1
            % the base case with "_mu1" (paper default) if there, else the first
            k = find(endsWith(b, "_mu1"), 1); if isempty(k), k = 1; end
            fprintf('  %s: %d base cases match, using %s\n', seas{i, 1}, numel(b), b(k));
            b = b(k);
        end
        base(i) = b;
    end
    keep = base ~= "";
    seas = seas(keep, :); base = base(keep);
    if isempty(base), warning('No representative seas found for the noise tables.'); return; end
    val = @(b, m, f) local_by_record(NS, b, m, f);

    % --- S2_table_noise_rule: median error, 2 x 2 + best q ---------------
    % REVISION 21: strategy names of Table tab:strategies; best q last
    cols = ["disc_equal", "disc_sampling", "ml_equal", "ml_sampling", "best_equal", "best_sampling"];
    fid = fopen(fullfile(table_dir, ['S2_table_noise_rule' sfx '.tex']), 'w');
    fprintf(fid, '%% Generated by script_inverse_problem_06_revision_tables.m (median over the records)\n');
    % REVISION 21: strategies | references (grey); per row the best strategy
    % green, a failed one (>= 100) red. Needs colortbl and the colours
    % tabbest, tabfail, tabref (main.tex).
    fprintf(fid, '\\begin{tabular}{@{}lcccc|>{\\columncolor{tabref}}c>{\\columncolor{tabref}}c@{}}\n\\toprule\n');
    fprintf(fid, 'Sea & DP-E & DP-S & ML-E & ML-S & best-E & best-S \\\\\n\\midrule\n');
    rowsT = table();
    for i = 1:numel(base)
        fprintf(fid, '%s', seas{i, 2});
        r = table(string(seas{i, 1}), base(i), 'VariableNames', {'Sea', 'BaseID'});
        v = nan(1, numel(cols)); txt = cell(1, numel(cols));
        for j = 1:numel(cols)
            x = val(base(i), cols(j), 'SpectrumRelError');
            v(j) = median(x); txt{j} = local_num_g(v(j));
            r.(char(cols(j))) = string(sprintf('%.3g [%.3g, %.3g]', median(x), min(x), max(x)));
        end
        txt = local_color_cells(v, 2, txt);
        fprintf(fid, ' & %s', txt{:});
        fprintf(fid, ' \\\\\n'); rowsT = [rowsT; r]; %#ok<AGROW>
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n'); fclose(fid);
    writetable(rowsT, fullfile(table_dir, ['S2_table_noise_rule' sfx '.csv']));

    % --- S2_table_strategies (REVISION 22): all strategies of Table
    % tab:strategies in one table (replaces S2_table_noise_rule and
    % S2_table_adaptive in the paper): one q (DP-E, DP-S, ML-E, ML-S), a q_k
    % per line (aCM), and the best q (grey). AR(1) only.
    if has_adapt && isempty(sfx)
    cols = ["disc_equal", "disc_sampling", "ml_equal", "ml_sampling", "adapt_cm", "best_equal", "best_sampling"];
    fid = fopen(fullfile(table_dir, 'S2_table_strategies.tex'), 'w');
    fprintf(fid, '%% Generated by script_inverse_problem_06_revision_tables.m (median over the records)\n');
    fprintf(fid, '\\begin{tabular}{@{}lccccc|>{\\columncolor{tabref}}c>{\\columncolor{tabref}}c@{}}\n\\toprule\n');
    fprintf(fid, [' & \\multicolumn{4}{c}{one $q$} & $q_k$ per line & \\multicolumn{2}{c}{reference} \\\\\n' ...
        '\\cmidrule(lr){2-5}\\cmidrule(lr){6-6}\\cmidrule(lr){7-8}\n' ...
        'Sea & DP-E & DP-S & ML-E & ML-S & aCM & best-E & best-S \\\\\n\\midrule\n']);
    for i = 1:numel(base)
        fprintf(fid, '%s', seas{i, 2});
        v = nan(1, numel(cols)); txt = cell(1, numel(cols));
        for j = 1:numel(cols)
            v(j) = median(val(base(i), cols(j), 'SpectrumRelError')); txt{j} = local_num_g(v(j));
        end
        txt = local_color_cells(v, 2, txt);
        fprintf(fid, ' & %s', txt{:});
        fprintf(fid, ' \\\\\n');
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n'); fclose(fid);
    end

    % --- S2_table_noise_bounds: coverage (posterior, Monte Carlo) --------
    % REVISION 20: posterior coverage of the three rules (equal weights for
    % the discrepancy principle and covariance matching, sampling-error weights
    % for the likelihood), and the sampling error propagated (Monte Carlo)
    % REVISION 21: posterior coverage only (the Monte Carlo columns stay in the csv)
    cv = {'disc_equal', 'Coverage2sd'; 'ml_sampling', 'Coverage2sd'; 'adapt_cm', 'Coverage2sd'};
    cvx = {'disc_equal', 'Coverage2sdMC'; 'ml_sampling', 'Coverage2sdMC'};
    fid = fopen(fullfile(table_dir, ['S2_table_noise_bounds' sfx '.tex']), 'w');
    fprintf(fid, '%% Generated by script_inverse_problem_06_revision_tables.m (median coverage in %%)\n');
    fprintf(fid, '\\begin{tabular}{@{}lccc@{}}\n\\toprule\n');
    fprintf(fid, 'Sea & DP-E & ML-S & aCM \\\\\n\\midrule\n');
    rowsT = table();
    for i = 1:numel(base)
        fprintf(fid, '%s', seas{i, 2});
        r = table(string(seas{i, 1}), 'VariableNames', {'Sea'});
        for j = 1:size(cv, 1)
            x = 100 * val(base(i), cv{j, 1}, cv{j, 2});
            fprintf(fid, ' & %s', local_pct(median(x)));
            r.([cv{j, 1} '_' cv{j, 2}]) = string(sprintf('%.0f [%.0f, %.0f]', median(x), min(x), max(x)));
        end
        for j = 1:size(cvx, 1)
            x = 100 * val(base(i), cvx{j, 1}, cvx{j, 2});
            r.([cvx{j, 1} '_' cvx{j, 2}]) = string(sprintf('%.0f [%.0f, %.0f]', median(x), min(x), max(x)));
        end
        fprintf(fid, ' \\\\\n'); rowsT = [rowsT; r]; %#ok<AGROW>
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n'); fclose(fid);
    writetable(rowsT, fullfile(table_dir, ['S2_table_noise_bounds' sfx '.csv']));

    % --- S2_table_adaptive: global and adaptive q (AR(1) only) -----------
    % REVISION 21: aML-S dropped; aCM-est (error size from the starting run)
    % next to aCM (sampling error per line)
    % REVISION 21 (26 Nov): aCM-est (adapt_cm_prof) and the extra row removed
    cols = ["disc_equal", "ml_sampling", "adapt_cm", "best_equal"];
    if has_adapt
    % REVISION 21: one more row, a sea where the starting q is far off
    % (unidirectional, T_p = 5 s, U = 10 m/s); this table only
    seas_a = seas; base_a = base;
    bx = unique(NS.BaseID(startsWith(NS.BaseID, "SS_Tp05_U010_single") & contains(NS.StudyTags, "SS_")));
    if false && ~isempty(bx)   %#ok<UNRCH> extra row switched off
        seas_a(end+1, :) = {'SS_Tp05_U010_single', '$T_p = 5$~s, unidir., $U = 10$~m/s'};
        base_a(end+1) = bx(1);
    end
    fid = fopen(fullfile(table_dir, 'S2_table_adaptive.tex'), 'w');
    fprintf(fid, ['%% Generated by script_inverse_problem_06_revision_tables.m: median error ' ...
        '(records better than the discrepancy, equal weights)\n']);
    fprintf(fid, '\\begin{tabular}{@{}lccc|>{\\columncolor{tabref}}c@{}}\n\\toprule\n');
    fprintf(fid, [' & \\multicolumn{2}{c}{one $q$} & $q_k$ per line & \\\\\n' ...
        '\\cmidrule(lr){2-3}\\cmidrule(lr){4-4}\n' ...
        'Sea & DP-E & ML-S & aCM & best-E \\\\\n\\midrule\n']);
    rowsT = table();
    for i = 1:numel(base_a)
        ref = val(base_a(i), "disc_equal", 'SpectrumRelError');
        fprintf(fid, '%s', seas_a{i, 2});
        r = table(string(seas_a{i, 1}), 'VariableNames', {'Sea'});
        v = nan(1, numel(cols)); txt = cell(1, numel(cols));
        for j = 1:numel(cols)
            c = cols(j);
            x = val(base_a(i), c, 'SpectrumRelError'); v(j) = median(x);
            if any(c == ["disc_equal", "best_equal"]) || numel(x) ~= numel(ref)
                txt{j} = local_num_g(v(j));
            else
                txt{j} = sprintf('%s (%d)', local_num_g(v(j)), sum(x < ref));
            end
            r.(char(c)) = string(sprintf('%.3g [%.3g, %.3g]', median(x), min(x), max(x)));
        end
        txt = local_color_cells(v, 1, txt);
        fprintf(fid, ' & %s', txt{:});
        fprintf(fid, ' \\\\\n'); rowsT = [rowsT; r]; %#ok<AGROW>
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n'); fclose(fid);
    writetable(rowsT, fullfile(table_dir, 'S2_table_adaptive.csv'));
    end

    % --- Part B, S5_table_rules_all: every case, per sea type ------------
    % error divided by the best-q error (equal weights) of the same record
    cols = ["disc_equal", "disc_sampling", "ml_equal", "ml_sampling", "adapt_cm"];
    if ~has_adapt, cols = cols(1:4); end
    worst = struct();
    B = NS(NS.SelectionMode == "best_equal", {'CaseID', 'SpectrumRelError'});
    B.Properties.VariableNames{'SpectrumRelError'} = 'ErrBest';
    groups = [unique(NS.SeaType); "all"];
    rowsT = table();
    for g = groups.'
        if g == "all", Tg = NS; else, Tg = NS(NS.SeaType == g, :); end
        r = table(g, numel(unique(Tg.CaseID)), 'VariableNames', {'SeaType', 'N'});
        for c = cols
            D = innerjoin(Tg(Tg.SelectionMode == c, {'CaseID', 'SpectrumRelError'}), B, 'Keys', 'CaseID');
            r.(char(c)) = median(D.SpectrumRelError ./ D.ErrBest);
            if g == "all", worst.(char(c)) = max(D.SpectrumRelError ./ D.ErrBest); end
        end
        % REVISION 20: (i) covariance matching, (ii) likelihood (sampling-error
        % weights): fraction of records more accurate than the discrepancy
        % principle with equal weights
        a = innerjoin(Tg(Tg.SelectionMode == "ml_sampling", {'CaseID', 'SpectrumRelError'}), ...
            Tg(Tg.SelectionMode == "disc_equal", {'CaseID', 'SpectrumRelError'}), 'Keys', 'CaseID');
        r.ml_sampling_better = mean(a.SpectrumRelError_left < a.SpectrumRelError_right);
        r.adapt_cm_better = NaN;
        if has_adapt
            a = innerjoin(Tg(Tg.SelectionMode == "adapt_cm", {'CaseID', 'SpectrumRelError'}), ...
                Tg(Tg.SelectionMode == "disc_equal", {'CaseID', 'SpectrumRelError'}), 'Keys', 'CaseID');
            r.adapt_cm_better = mean(a.SpectrumRelError_left < a.SpectrumRelError_right);
        end
        rowsT = [rowsT; r]; %#ok<AGROW>
    end
    writetable(rowsT, fullfile(table_dir, ['S5_table_rules_all' sfx '.csv']));
    fid = fopen(fullfile(table_dir, ['S5_table_rules_all' sfx '.tex']), 'w');
    fprintf(fid, ['%% Generated by script_inverse_problem_06_revision_tables.m: median of ' ...
        'error / best-q error (equal weights) over the records; last two columns: %% of records\n']);
    if has_adapt
    fprintf(fid, '\\begin{tabular}{@{}lrccccc|cc@{}}\n\\toprule\n');
    fprintf(fid, [' & & \\multicolumn{4}{c}{one $q$} & $q_k$ per line & ' ...
        '\\multicolumn{2}{c}{better than DP-E [\\%%]} \\\\\n' ...
        '\\cmidrule(lr){3-6}\\cmidrule(lr){7-7}\\cmidrule(lr){8-9}\n' ...
        'Sea & $n$ & DP-E & DP-S & ML-E & ML-S & aCM & aCM & ML-S \\\\\n\\midrule\n']);
    else
    fprintf(fid, '\\begin{tabular}{@{}lrccccc@{}}\n\\toprule\n');
    fprintf(fid, [' & & \\multicolumn{2}{c}{discrepancy} & \\multicolumn{2}{c}{likelihood} & ' ...
        'better [\\%%] \\\\\n\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-7}\n' ...
        'Sea & $n$ & equal & sampling & equal & sampling & (i) \\\\\n\\midrule\n']);
    end
    for i = 1:height(rowsT)
        st_ = string(rowsT.SeaType(i)); if st_ == "single", st_ = "unidirectional"; end
        fprintf(fid, '%s & %d', strrep(char(st_), '_', '\_'), rowsT.N(i));
        v = arrayfun(@(c) rowsT.(char(c))(i), cols);
        txt = local_color_cells(v, 0, arrayfun(@(x) local_num_g(x), v, 'UniformOutput', false));
        fprintf(fid, ' & %s', txt{:});
        if has_adapt
            fprintf(fid, ' & %.0f & %.0f \\\\\n', 100 * rowsT.adapt_cm_better(i), 100 * rowsT.ml_sampling_better(i));
        else
            fprintf(fid, ' & %.0f \\\\\n', 100 * rowsT.ml_sampling_better(i));
        end
        if i == height(rowsT) - 1, fprintf(fid, '\\midrule\n'); end
    end
    % REVISION 21: worst record over all records (robustness)
    fprintf(fid, 'maximum ratio & %d', rowsT.N(end));   % FIX 23: per strategy, not one record
    v = arrayfun(@(c) worst.(char(c)), cols);
    txt = local_color_cells(v, 0, arrayfun(@(x) local_num_g(x), v, 'UniformOutput', false));
    fprintf(fid, ' & %s', txt{:});
    if has_adapt, fprintf(fid, ' & & \\\\\n'); else, fprintf(fid, ' & \\\\\n'); end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n'); fclose(fid);
    fprintf('\nNoise model x rule study, all cases (error / best-q error):\n'); disp(rowsT);
end

function s = local_color_cells(v, nref, s)
    % REVISION 21: colour the cells of one table row. v: values; the last
    % nref columns are references (not coloured). Among the strategies, the
    % smallest value is filled green (tabbest), values >= 100 (a strategy
    % that removed the smoothing) red (tabfail).
    % FIX 23: the best value is also bold (readable in greyscale), and
    % values equal to it after rounding to two decimals are marked alike.
    % The references (last nref columns) are excluded.
    ns = numel(v) - nref;
    vv = v(1:ns); vv(~isfinite(vv)) = Inf; vr = round(100 * vv) / 100; mb = min(vr);
    for j = 1:ns
        if v(j) >= 100
            s{j} = ['\cellcolor{tabfail}' s{j}];
        elseif vr(j) == mb
            s{j} = ['\cellcolor{tabbest}\textbf{' s{j} '}'];
        end
    end
end

function x = local_by_record(NS, base, mode, field)
    % one value per record, sorted by case ID (records line up across modes)
    T = sortrows(NS(NS.BaseID == base & NS.SelectionMode == mode, :), 'CaseID');
    x = double(T.(field));
end

function s = local_pct(x)
    if ~isfinite(x), s = '--'; else, s = sprintf('%.0f', x); end
end

function local_write_blocks_tex(B, sbe, file, rule, best, layout)
    % One block per studied variable: a row per value, with the spectrum
    % error of SBE AR(1) with q by the given rule (median [min, max] over the
    % records) and with the best q (median). REVISION 20, layout:
    %   "prior": also the best-q error of SBE AR(2) (the rule is AR(1) only)
    %   "ar1":   SBE AR(1) only. Baseline marked *.
    %   "side":  as "ar1", with the blocks side by side (FIX 25: a wide,
    %            short table instead of a narrow, tall one)
    if nargin < 6, layout = "ar1"; end
    if layout == "side"
        local_write_blocks_side(B, file, rule, best); return
    end
    fid = fopen(file, 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_06_revision_tables.m\n');
    fprintf(fid, ['%% eps_S with q by %s: median [min, max] over the records; ' ...
        'best q: median with the best q (%s); * baseline; bold: key result\n'], rule, best);
    if layout == "prior"
        ncol = 4;
        fprintf(fid, '\\begin{tabular}{@{}l cc c@{}}\n\\toprule\n');
        fprintf(fid, [' & \\multicolumn{2}{c}{SBE AR(1)} & SBE AR(2) \\\\\n' ...
            '\\cmidrule(lr){2-3}\\cmidrule(lr){4-4}\n']);
        fprintf(fid, 'Setting & $\\varepsilon_S$ & best $q$ & best $q$ \\\\\n\\midrule\n');
    else
        ncol = 3;
        fprintf(fid, '\\begin{tabular}{@{}l cc@{}}\n\\toprule\n');
        fprintf(fid, 'Setting & $\\varepsilon_S$ & best $q$ \\\\\n\\midrule\n');
    end
    for b = 1:size(B, 1)
        T = B{b,2}; fac = B{b,3}; lab = B{b,4}; base = B{b,5};
        hl = []; if size(B, 2) >= 6, hl = B{b,6}; end
        if b > 1, fprintf(fid, '\\addlinespace\n'); end
        fprintf(fid, '\\multicolumn{%d}{@{}l}{\\emph{%s}} \\\\\n', ncol, B{b,1});
        vals = unique(T.(fac));
        if isstring(vals) || iscellstr(vals)
            labs = string(arrayfun(@(v) lab(v), string(vals), 'UniformOutput', false));
            [~, o] = sort(local_model_error_order(labs)); vals = vals(o);
        end
        for i = 1:numel(vals)
            v = vals(i);
            if isstring(vals) || iscellstr(vals)
                Tv = T(string(T.(fac)) == string(v), :); L = lab(string(v));
                isb = strcmp(L, base);
            else
                Tv = T(T.(fac) == v, :); L = lab(v);
                isb = abs(v - base) < 1e-9;
            end
            if isb, L = [L '$^\ast$']; end
            bold = ~isempty(hl) && isnumeric(v) && any(abs(v - hl) < 1e-9);
            fprintf(fid, '\\quad %s', L);
            d = Tv.SpectrumRelError(Tv.Solver == "sbe_rw" & Tv.SelectionMode == rule);
            o = Tv.SpectrumRelError(Tv.Solver == "sbe_rw" & Tv.SelectionMode == best);
            if isempty(d)
                fprintf(fid, ' & -- & --');
            else
                cell = sprintf('%.2f [%.2f, %.2f]', median(d), min(d), max(d));
                if bold, cell = ['\textbf{' cell '}']; end
                fprintf(fid, ' & %s & %.2f', cell, median(o));
            end
            if layout == "prior"
                o2 = Tv.SpectrumRelError(Tv.Solver == "sbe_ar2" & Tv.SelectionMode == best);
                if isempty(o2), fprintf(fid, ' & --'); else, fprintf(fid, ' & %.2f', median(o2)); end
            end
            fprintf(fid, ' \\\\\n');
        end
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
end

function local_write_blocks_side(B, file, rule, best)
    % FIX 25: one block of three columns (setting, eps_S, best q) per studied
    % variable, the blocks next to each other. Numeric factors only.
    nb = size(B, 1); R = cell(nb, 1);
    for b = 1:nb
        T = B{b,2}; fac = B{b,3}; lab = B{b,4}; base = B{b,5};
        hl = []; if size(B, 2) >= 6, hl = B{b,6}; end
        vals = unique(T.(fac)); rows = strings(numel(vals), 1);
        for i = 1:numel(vals)
            v = vals(i); Tv = T(T.(fac) == v, :); L = lab(v);
            if abs(v - base) < 1e-9, L = [L '$^\ast$']; end
            d = Tv.SpectrumRelError(Tv.Solver == "sbe_rw" & Tv.SelectionMode == rule);
            o = Tv.SpectrumRelError(Tv.Solver == "sbe_rw" & Tv.SelectionMode == best);
            if isempty(d)
                rows(i) = sprintf('%s & -- & --', L);
            else
                cl = sprintf('%.2f [%.2f, %.2f]', median(d), min(d), max(d));
                if ~isempty(hl) && any(abs(v - hl) < 1e-9), cl = ['\textbf{' cl '}']; end
                rows(i) = sprintf('%s & %s & %.2f', L, cl, median(o));
            end
        end
        R{b} = rows;
    end
    fid = fopen(file, 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_06_revision_tables.m\n');
    fprintf(fid, ['%% eps_S with q by %s: median [min, max] over the records; ' ...
        'best q: median with the best q (%s); * baseline; bold: key result\n'], rule, best);
    fprintf(fid, '\\begin{tabular}{@{}%s@{}}\n\\toprule\n', ...
        strjoin(repmat("lcc", 1, nb), "@{\hspace{1.2em}}"));
    hd = strings(1, nb); cm = strings(1, nb); sh = strings(1, nb);
    for b = 1:nb
        hd(b) = sprintf('\\multicolumn{3}{c}{%s}', B{b,1});
        cm(b) = sprintf('\\cmidrule(lr){%d-%d}', 3*b - 2, 3*b);
        sh(b) = 'Setting & $\varepsilon_S$ & best $q$';
    end
    fprintf(fid, '%s \\\\\n%s\n%s \\\\\n\\midrule\n', strjoin(hd, ' & '), strjoin(cm, ''), strjoin(sh, ' & '));
    nr = max(cellfun(@numel, R));
    for i = 1:nr
        cells = strings(1, nb);
        for b = 1:nb
            if i <= numel(R{b}), cells(b) = R{b}(i); else, cells(b) = ' & & '; end
        end
        fprintf(fid, '%s \\\\\n', strjoin(cells, ' & '));
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
end

function s = local_model_error_label(id)
    % BaseID token (e.g. _Mam10_, _Chp5_, _EIp10_) -> label; 'none' otherwise.
    id = string(id);
    tok = regexp(char(id), '_(Ma|Ch|EI)([mp])(\d+)_', 'tokens', 'once');
    if isempty(tok), s = 'none'; return; end
    par = struct('Ma', 'added mass', 'Ch', 'damping', 'EI', 'stiffness');
    sg = '+'; if tok{2} == 'm', sg = '-'; end
    s = sprintf('%s $%s%s\\,\\%%$', par.(tok{1}), sg, tok{3});
end

function k = local_model_error_order(labs)
    % none first, then added mass, damping, stiffness, each from -10 to +10 %
    k = zeros(size(labs));
    pars = ["added mass", "damping", "stiffness"];
    for i = 1:numel(labs)
        L = labs(i);
        if L == "none", k(i) = 0; continue; end
        p = find(arrayfun(@(q) startsWith(L, q), pars), 1);
        v = str2double(regexp(char(L), '[-+]\d+', 'match', 'once'));
        k(i) = 100 * p + v;
    end
end

function T = local_pm10(T)
    % Model-error block of the robustness table: baseline and the +-10 % rows.
    keep = cellfun(@isempty, regexp(cellstr(string(T.BaseID)), '_(Ma|Ch|EI)[mp]5_', 'once'));
    T = T(keep, :);
end

function local_write_selection_tex(R, file)
    % Error with q chosen by each rule, and its ratio to the error with the
    % best q: median [min, max] over all settings and records.
    fid = fopen(file, 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_06_revision_tables.m\n');
    fprintf(fid, '\\begin{tabular}{@{}ll cc cc@{}}\n\\toprule\n');
    fprintf(fid, [' & & \\multicolumn{2}{c}{SBE AR(1)} & \\multicolumn{2}{c}{SBE AR(2)} \\\\\n' ...
        '\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\n']);
    fprintf(fid, ['Sea & Rule & $\\varepsilon_S$ & ratio to best $q$ & $\\varepsilon_S$ & ' ...
        'ratio to best $q$ \\\\\n\\midrule\n']);
    seas = ["single", "spread"]; seal = ["unidirectional", "spread"];
    rules = ["disc_equal", "disc_sampling", "ml_equal", "ml_sampling"];
    rl = ["discrepancy, equal weights", "discrepancy, sampling-error weights", ...
          "likelihood, equal weights", "likelihood, sampling-error weights"];
    for s = 1:2
        if s > 1, fprintf(fid, '\\addlinespace\n'); end
        % best-q error of this sea type, for reference
        fprintf(fid, '%s & best $q$', seal(s));
        for nm = ["sbe_rw", "sbe_ar2"]
            m = R.SeaType == seas(s) & R.Solver == nm;
            if ~any(m), fprintf(fid, ' & -- & --'); continue; end
            fprintf(fid, ' & %s & 1', local_num_g(R.ErrBestMedian(find(m, 1))));
        end
        fprintf(fid, ' \\\\\n');
        for r = 1:numel(rules)
            fprintf(fid, ' & %s', rl(r));
            for nm = ["sbe_rw", "sbe_ar2"]
                m = R.SeaType == seas(s) & R.Rule == rules(r) & R.Solver == nm;
                if ~any(m), fprintf(fid, ' & -- & --'); continue; end
                x = R(find(m, 1), :);
                cell = sprintf('%s [%s, %s]', local_num_g(x.RatioMedian), ...
                    local_num_g(x.RatioMin), local_num_g(x.RatioMax));
                e = local_num_g(x.ErrMedian);
                if rules(r) == "ml_sampling"
                    cell = ['\textbf{' cell '}']; e = ['\textbf{' e '}'];
                end
                fprintf(fid, ' & %s & %s', e, cell);
            end
            fprintf(fid, ' \\\\\n');
        end
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
end

function s = local_num_g(x)
    % REVISION 21: large values (a rule that removed the smoothing) as an
    % order of magnitude
    if x >= 100, s = sprintf('$\\sim\\!10^{%d}$', floor(log10(x))); else, s = sprintf('%.2f', x); end
end

function local_write_negativity_tex(K, file)
    % REVISION 20: negative part of the raw estimate for the three rules (SBE
    % AR(1)), and the error of the case-study rule before and after clipping.
    fid = fopen(file, 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_06_revision_tables.m\n');
    fprintf(fid, '\\begin{tabular}{@{}lrr ccc cc@{}}\n\\toprule\n');
    fprintf(fid, [' & & & \\multicolumn{3}{c}{negative part [\\%%]} & ' ...
        '\\multicolumn{2}{c}{$\\varepsilon_S$, aCM} \\\\\n' ...
        '\\cmidrule(lr){4-6}\\cmidrule(lr){7-8}\n']);
    fprintf(fid, ['Sea & $T_p$ [s] & $U$ [m/s] & DP-E & ML-S & aCM & ' ...
        'raw & clipped \\\\\n\\midrule\n']);
    keys = unique(K(:, {'SeaType', 'Tp', 'U'}), 'rows');
    keys = sortrows(keys, {'SeaType', 'Tp', 'U'}, {'ascend', 'ascend', 'ascend'});
    last = "";
    for i = 1:height(keys)
        sea = string(keys.SeaType(i)); lab = "";
        if sea ~= last
            if last ~= "", fprintf(fid, '\\addlinespace\n'); end
            lab = ifelse_str(sea == "single", "unidirectional", "spread"); last = sea;
        end
        fprintf(fid, '%s & %g & %g', lab, keys.Tp(i), keys.U(i));
        sel = @(m) K.SeaType == keys.SeaType(i) & K.Tp == keys.Tp(i) & K.U == keys.U(i) & K.SelectionMode == m;
        for m = ["disc_equal", "ml_sampling", "adapt_cm"]
            x = K(find(sel(m), 1), :);
            if isempty(x), fprintf(fid, ' & --'); else, fprintf(fid, ' & %.1f', 100 * x.NegEnergyMedian); end
        end
        x = K(find(sel("adapt_cm"), 1), :);
        if isempty(x), fprintf(fid, ' & -- & --');
        else, fprintf(fid, ' & %.2f & %.2f', x.ErrRawMedian, x.ErrProjectedMedian); end
        fprintf(fid, ' \\\\\n');
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
end

function y = ifelse_str(c, a, b)
    if c, y = a; else, y = b; end
end

function s = local_sci(x)
    % 3.2e-11 -> $3.2\times10^{-11}$
    if ~isfinite(x), s = '--'; return; end
    e = floor(log10(x));
    s = sprintf('$%.1f\\times10^{%d}$', x / 10^e, e);
end

function local_write_variables_tex(file)
    % REVISION 22: numerical settings of the simulation and the inverse
    % analysis in one table (replaces the former variables table and the
    % grids table). Groups follow the stages A-E of the flow chart
    % (fig:flowchart). Columns: quantity, baseline, values studied.
    V = {
      'A', 'Sea state', '', '';
      '',  'Peak period $T_p$', '9 s', '5, 15 s';
      '',  'Significant wave height $H_s$; peak enhancement $\gamma$', '3 m; 3.3', '--';
      '',  'Directional distribution', 'spread, $s = 2$, $\bar\beta = 180^\circ$', 'unidirectional; two-peaked';
      '',  'Forward speed $U$', '0 m/s', '5, 10 m/s';
      'B', 'Simulation', '', '';
      '',  'Modes; water depth', '8; deep water', '--';
      '',  'Heading grid', '$90^\circ$--$270^\circ$, $1^\circ$', '--';
      '',  'Frequency spacing', '$2\pi/(5.2$ h$)$, about 50 per line', '--';
      'C', 'Measurements', '', '';
      '',  'Vertical accelerometers $N_y$', '8', '2, 4, 6$^{a}$';
      '',  'Sampling rate $f_s$', '20 Hz', '--';
      '',  'Welch segments $N_s$ (record duration)', '100 (5.2 h)', '5 (18 min), 20 (1.1 h)';
      '',  'Signal-to-noise ratio', '20 dB', '5, 10, 30 dB';
      '',  'Records per setting', '10', '--';
      'D', 'Inverse model', '', '';
      '',  'Modes $N_m$', '8', '2, 4, 6';
      '',  'Frequency lines; spacing $\Delta\omega$', '0.30--4.39 rad/s$^{b}$; 0.0171 rad/s', '--';
      '',  'Folded heading grid', '$90^\circ$--$180^\circ$, $5^\circ$ ($N_\beta = 19$)', '$10^\circ$ (10), $15^\circ$ (7)';
      '',  'Error in $\mathbf{M}_h$, $\mathbf{C}_h$ or $EI$', 'none', '$\pm5$, $\pm10\,\%$';
      'E', 'Estimation', '', '';
      '',  'Prior order', 'AR(1), AR(2)$^{c}$', '--';
      '',  'Autoregressive coefficient $\rho$', '0.95', '0.9, 0.98, 1';
      '',  'Heading weight $\mu$', '1', '0, 0.1, 10'};
    fid = fopen(file, 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_06_revision_tables.m\n');
    fprintf(fid, '\\begin{tabular}{@{}l l l@{}}\n\\toprule\n');
    fprintf(fid, 'Quantity & Baseline & Other values studied \\\\\n');
    for i = 1:size(V, 1)
        if ~isempty(V{i,1})
            fprintf(fid, '\\midrule\n\\multicolumn{3}{@{}l}{\\emph{%s. %s}} \\\\\n', V{i,1}, V{i,2});
        else
            fprintf(fid, '%s & %s & %s \\\\\n', V{i,2:4});
        end
    end
    fprintf(fid, '\\bottomrule\n');
    fprintf(fid, ['\\multicolumn{3}{@{}p{0.95\\linewidth}@{}}{\\footnotesize $^{a}$ Subsets of the eight sensors, ' ...
        'in the identifiability study only (Section~\\ref{sec:case_model}). $^{b}$ $N_\\omega = 240$ lines at $U = 0$; ' ...
        'at forward speed the lines extend to the highest encounter frequency. $^{c}$ $q_k$ by aCM for AR(1); ' ...
        'one $q$ by DP-E for AR(2).}\n']);
    fprintf(fid, '\\end{tabular}\n');
end

function local_write_studies(C, table_dir)
    % The studies of the results sections, one row each. Everything not
    % listed is at the baseline of Table tab:variables. The numbers of
    % parameter sets and records are counted from the catalog.
    % Columns of S: section index, study, varied, other differences from
    % the baseline, catalog tag ('' = no estimation, '*' = all estimation).
    S = {
      '1', 'Directional information in the data', ...
          '$N_y = 2$, 4, 6, 8; $\Delta\beta$; $U$', 'forward model only', '';
      '2', 'Batch and sequential forms', ...
          '--', 'all parameter sets of Sects.~\ref{sec:res_hyper}--\ref{sec:res_robust}', '*';
      '3', 'Noise model and rule for $q$', ...
          'equal, sampling-error weights; discrepancy, likelihood, $q_k$ per line; best $q$', 'all parameter sets', '*';
      '4', 'Autoregressive coefficient $\rho$', ...
          '$\rho = 0.9$, 0.95, 0.98, 1', 'unidirectional and spread', 'HP_rho';
      '4', 'Heading smoothing $\mu$', ...
          '$\mu = 0$, 0.1, 1, 10', '--', 'HP_mu';
      '4', 'Heading grid $\Delta\beta$', ...
          '$\Delta\beta = 5^\circ$, $10^\circ$, $15^\circ$', '--', 'HP_grid';
      '5', 'Sea state and forward speed', ...
          '$T_p = 5$, 9, 15 s; $U = 0$, 5, 10 m/s', 'unidirectional (all); spread ($T_p = 9$ s, or $U = 0$)', 'SS_';
      '6', 'Record length', ...
          '$N_s = 5$, 20, 100', '--', 'RB_segments';
      '6', 'Sensor noise', ...
          'SNR = 5, 10, 20, 30 dB', '--', 'RB_noise';
      '6', 'Model error, $T_p = 9$ s', ...
          'added mass, damping, stiffness $\pm5$, $\pm10\,\%$', '--', 'RB_model_error';
      '6', 'Model error, $T_p = 5$ s', ...
          'added mass, damping, stiffness $\pm5$, $\pm10\,\%$', '$T_p = 5$ s', 'RB_tp05_model_error';
      '6', 'Number of modes, $U = 0$', ...
          '$N_m = 2$, 4, 6, 8 (inverse model)', '--', 'RB_modes';
      '6', 'Number of modes, $U = 10$ m/s', ...
          '$N_m = 2$, 4, 6, 8 (inverse model)', '$U = 10$ m/s', 'RB_u10_modes';
      '3', 'Two-peaked sea', ...   % FIX 26: discussed in Section 5.2
          '--', 'wind sea plus swell (Sect.~\ref{sec:case_seastates})', 'BM_bimodal';
      '7', 'Uncertainty bounds', ...
          '--', 'sea states of Sect.~\ref{sec:res_seastate}', 'SS_'};
    B = unique(C(:, {'BaseID', 'CaseID', 'StudyTags'}), 'rows');
    nS = nan(size(S, 1), 1); nR = nan(size(S, 1), 1);
    for i = 1:size(S, 1)
        tag = S{i,5};
        if isempty(tag), continue; end
        if strcmp(tag, '*')
            in = contains(B.StudyTags, ["HP_", "SS_", "RB_", "BM_"]);
        else
            in = contains(B.StudyTags, tag);
        end
        ids = unique(B.BaseID(in));
        nS(i) = numel(ids);
        nR(i) = median(arrayfun(@(b) sum(B.BaseID(in) == b), ids));
    end
    T = cell2table(S(:, 1:4), 'VariableNames', {'Section', 'Study', 'Varied', 'OtherSettings'});
    T.ParameterSets = nS; T.RecordsPerSet = nR;
    writetable(T, fullfile(table_dir, 'S0_table_studies.csv'));
    fid = fopen(fullfile(table_dir, 'S0_table_studies.tex'), 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_06_revision_tables.m\n');
    seclab = {'sec:res_sensor', 'app:equivalence', 'sec:res_rule', 'sec:res_hyper', ...
              'sec:res_seastate', 'sec:res_robust', 'sec:res_uncertainty'};   % REVISION 21
    fprintf(fid, ['\\begin{tabularx}{\\linewidth}{@{}l >{\\raggedright\\arraybackslash}p{0.25\\linewidth} ' ...
        '>{\\raggedright\\arraybackslash}X >{\\raggedright\\arraybackslash}X r@{}}\n\\toprule\n']);
    fprintf(fid, 'Sect. & Study & Varied & Differences from the baseline & Sets \\\\\n\\midrule\n');
    last = '';
    for i = 1:height(T)
        sec = T.Section{i};
        if ~isempty(last) && ~strcmp(sec, last), fprintf(fid, '\\midrule\n'); end
        lab = sprintf('\\ref{%s}', seclab{str2double(sec)}); if strcmp(sec, last), lab = ''; end
        last = sec;
        n = '--';
        if isfinite(T.ParameterSets(i)), n = sprintf('%d', T.ParameterSets(i)); end
        fprintf(fid, '%s & %s & %s & %s & %s \\\\\n', lab, T.Study{i}, T.Varied{i}, ...
            T.OtherSettings{i}, n);
    end
    fprintf(fid, '\\bottomrule\n\\end{tabularx}\n');
end

function local_equivalence_by_lambda(C, data_inverse, table_dir, fig_dir)
    Sset = load(fullfile(data_inverse, 'data_inverse_problem_01_settings_default.mat'), 'cfg');
    cfg = Sset.cfg;
    pairs = {'tik1', 'sbe_rw', 'lambda_tik1', 'Tik-1 / SBE AR(1)'; ...
             'tik2', 'sbe_ar2', 'lambda_tik2', 'Tik-2 / SBE AR(2)'};
    F = unique(C(:, {'CaseID', 'BaseID', 'StudyTags', 'SeaType', 'MuBeta', 'ResultFile'}), 'rows');
    F = F(~contains(F.StudyTags, "EQ_") | contains(F.StudyTags, ["HP_", "SS_", "RB_", "BM_"]), :);   % classical-prior runs are not a study of the paper
    nC = height(F);
    out = struct();
    for p = 1:size(pairs, 1)
        lam = double(cfg.(pairs{p,3})(:)).';
        out(p).lambda = lam;
        out(p).d = nan(nC, numel(lam));          % ||S_tik - S_sbe|| / ||S_tik||
        out(p).eT = nan(nC, numel(lam));         % error of Tik against the truth
        out(p).eS = nan(nC, numel(lam));         % error of SBE against the truth
        out(p).i_disc = nan(nC, 1);
    end
    fprintf('EQ per lambda: reading %d result files ...\n', nC);
    for c = 1:nC
        L = load(char(F.ResultFile(c)), 'result'); R = L.result;
        St = double(R.truth.sdir_on_inverse_grid); nt = max(norm(St, 'fro'), eps);
        for p = 1:size(pairs, 1)
            tn = pairs{p,1}; sn = pairs{p,2};
            if ~isfield(R.solvers, tn) || ~isfield(R.solvers, sn), continue; end
            T = R.solvers.(tn); S = R.solvers.(sn);
            if ~isfield(T, 'shat_all') || ~isfield(S, 'q_grid'), continue; end
            if isfield(S, 'shat_all'), SA = S.shat_all; else, SA = S.shat_allq; end
            ls = 1 ./ double(S.q_grid(:));
            for i = 1:numel(out(p).lambda)
                j = find(abs(log(ls) - log(out(p).lambda(i))) < 1e-8, 1);
                if isempty(j), continue; end
                A = double(T.shat_all(:,:,i)); B = double(SA(:,:,j));
                if all(isfinite(A(:)))
                    out(p).eT(c, i) = norm(A - St, 'fro') / nt;
                end
                if all(isfinite(B(:)))
                    out(p).eS(c, i) = norm(B - St, 'fro') / nt;
                end
                if all(isfinite(A(:))) && all(isfinite(B(:)))
                    out(p).d(c, i) = norm(A - B, 'fro') / max(norm(A, 'fro'), eps);
                end
            end
            if isfield(T, 'discrepancy') && isfield(T.discrepancy, 'lambda')
                [~, out(p).i_disc(c)] = min(abs(log(out(p).lambda) - log(T.discrepancy.lambda)));
            end
        end
    end
    % per study: difference at the lambda selected by the discrepancy
    % principle (the estimate that is reported), over all its settings and
    % records; a setting shared by several studies counts in each
    studies = {"\ref{sec:res_hyper} Hyper-parameters ($\rho$, $\mu$, $\Delta\beta$)", "HP_"; ...
               "\ref{sec:res_seastate} Sea state and forward speed", "SS_"; ...
               "\ref{sec:res_robust} Record length, noise, model error, modes", "RB_"; ...
               "\ref{sec:res_rule} Two-peaked sea", "BM_"; "All", ""};   % FIX 26: two-peaked sea in Section 5.2
    rows = {};
    for s = 1:size(studies, 1)
        in = true(nC, 1);
        if strlength(studies{s,2}) > 0, in = contains(F.StudyTags, studies{s,2}); end
        r = {studies{s,1}, numel(unique(F.BaseID(in))), sum(in)};
        for p = 1:size(pairs, 1)
            dd = nan(nC, 1);
            for c = find(in).'
                id = out(p).i_disc(c);
                if isfinite(id), dd(c) = out(p).d(c, id); end
            end
            r = [r, {median(dd(in), 'omitnan'), max(dd(in), [], 'omitnan')}]; %#ok<AGROW>
        end
        rows(end+1, :) = r; %#ok<AGROW>
    end
    T = cell2table(rows, 'VariableNames', {'Study', 'Settings', 'Cases', ...
        'Tik1SBEAR1Median', 'Tik1SBEAR1Max', 'Tik2SBEAR2Median', 'Tik2SBEAR2Max'});
    writetable(T, fullfile(table_dir, 'S2_table_equivalence.csv'));
    fid = fopen(fullfile(table_dir, 'S2_table_equivalence.tex'), 'w');
    fprintf(fid, '%% Generated by script_inverse_problem_06_revision_tables.m\n');
    fprintf(fid, ['%% ||S_Tik - S_SBE||_F / ||S_Tik||_F at the lambda (= 1/q) selected by the ' ...
        'discrepancy principle; median and largest value over all cases (settings x records)\n']);
    fprintf(fid, '{\\setlength{\\tabcolsep}{4pt}\n\\begin{tabular}{@{}lrr cc cc@{}}\n\\toprule\n');
    fprintf(fid, [' & & & \\multicolumn{2}{c}{Tik-1 / SBE AR(1)} & ' ...
        '\\multicolumn{2}{c}{Tik-2 / SBE AR(2)} \\\\\n\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\n']);
    fprintf(fid, 'Study (Sect.) & sets & records & median & max & median & max \\\\\n\\midrule\n');
    for i = 1:height(T)
        if T.Study{i} == "All", fprintf(fid, '\\midrule\n'); end
        fprintf(fid, '%s & %d & %d & %s & %s & %s & %s \\\\\n', T.Study{i}, T.Settings(i), ...
            T.Cases(i), local_sci(T.Tik1SBEAR1Median(i)), local_sci(T.Tik1SBEAR1Max(i)), ...
            local_sci(T.Tik2SBEAR2Median(i)), local_sci(T.Tik2SBEAR2Max(i)));
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}}\n');
    fclose(fid);
    disp(T);
    % per lambda: median and max of the difference over all cases
    rows = {};
    for p = 1:size(pairs, 1)
        for i = 1:numel(out(p).lambda)
            rows(end+1, :) = {string(pairs{p,4}), out(p).lambda(i), ...
                median(out(p).d(:, i), 'omitnan'), max(out(p).d(:, i), [], 'omitnan'), ...
                sum(out(p).i_disc == i)}; %#ok<AGROW>
        end
    end
    Q = cell2table(rows, 'VariableNames', {'Pair', 'Lambda', 'DiffMedian', 'DiffMax', ...
        'NSelectedHere'});
    writetable(Q, fullfile(table_dir, 'S2_table_equivalence_by_lambda.csv'));
    save(fullfile(table_dir, 'S2_equivalence_by_lambda.mat'), 'out', 'F', 'pairs');
    % working figure: difference against lambda, and where lambda is selected
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [60 60 1200 450]);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
    for p = 1:size(pairs, 1)
        ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
        lam = out(p).lambda;
        plot(ax, lam, median(out(p).d, 1, 'omitnan'), 'k-', 'LineWidth', 1.4, 'DisplayName', 'median');
        plot(ax, lam, max(out(p).d, [], 1, 'omitnan'), 'r--', 'LineWidth', 1.1, 'DisplayName', 'max');
        sel = lam(out(p).i_disc(isfinite(out(p).i_disc)));
        if ~isempty(sel)
            xr = [min(sel) max(sel)];
            patch(ax, xr([1 2 2 1]), [1e-16 1e-16 1e4 1e4], [0.85 0.92 1], ...
                'EdgeColor', 'none', 'FaceAlpha', 0.6, 'DisplayName', 'selected $\lambda$ (range)');
        end
        set(ax, 'XScale', 'log', 'YScale', 'log'); ylim(ax, [1e-16 1e4]);
        xlabel(ax, '$\lambda$', 'Interpreter', 'latex');
        ylabel(ax, '$\|S_{Tik} - S_{SBE}\| / \|S_{Tik}\|$', 'Interpreter', 'latex');
        text(ax, 0.02, 0.98, sprintf('(%s)', char('a' + p - 1)), 'Units', 'normalized', ...
            'Interpreter', 'latex', 'VerticalAlignment', 'top');
        legend(ax, 'Location', 'northoutside', 'Orientation', 'horizontal', 'Interpreter', 'latex', 'Box', 'off');
    end
    exportgraphics(fig, fullfile(fig_dir, 'S2_fig_equivalence.png'), 'Resolution', 150);
    exportgraphics(fig, fullfile(fig_dir, 'S2_fig_equivalence.pdf'), 'ContentType', 'vector');
    fid = fopen(fullfile(fig_dir, 'S2_fig_equivalence.tex'), 'w');
    fprintf(fid, ['%% Generated by script_inverse_problem_06_revision_tables.m\n' ...
        '\\begin{figure}[pos=!htbp]\n  \\centering\n  \\includegraphics[width=\\textwidth]{S2_fig_equivalence}\n' ...
        '  \\caption{Relative difference $\\|S_{\\mathrm{Tik}} - S_{\\mathrm{SBE}}\\|_F / ' ...
        '\\|S_{\\mathrm{Tik}}\\|_F$ between the batch (Tikhonov) and sequential (SBE) ' ...
        'estimates at every $\\lambda = 1/q$ of the sweep, over all %d cases: (a) Tik-1 and ' ...
        'SBE AR(1), (b) Tik-2 and SBE AR(2). Solid: median over the cases; dashed: largest. ' ...
        'Shaded: the range of $\\lambda$ selected by the discrepancy principle. The batch form ' ...
        'includes the prior on the initial state implied by the filter ($p_0 = 10^6$). ' ...
        'Differences appear only at the extremes of the sweep, where the problems are badly ' ...
        'conditioned.}\n  \\label{fig:equivalence}\n\\end{figure}\n'], nC);   % FIX 26
    fclose(fid);
    close(fig);
end

function K = local_summary(T, factors, solvers, sel_modes)
    % Median [min, max] over the records of every (factor value, solver,
    % selection rule).
    factors = cellstr(string(factors));
    T = T(ismember(T.Solver, solvers) & ismember(T.SelectionMode, sel_modes), :);
    if isempty(T), K = table(); return; end
    [g, K] = findgroups(T(:, [factors, {'Solver', 'SelectionMode'}]));
    K.N = splitapply(@numel, T.SpectrumRelError, g);
    K.ErrMedian = splitapply(@median, T.SpectrumRelError, g);
    K.ErrMin = splitapply(@min, T.SpectrumRelError, g);
    K.ErrMax = splitapply(@max, T.SpectrumRelError, g);
    K.HsErrMedian = splitapply(@median, T.HsRelError, g);
    K.HsErrMax = splitapply(@max, T.HsRelError, g);
end
