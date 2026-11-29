% ==========================================================================
% Pipeline 3 — Step 07 (NEW, revision)
%
% File:
%   script_inverse_problem_07_timing_study.m
%
% Purpose:
%   Controlled timing comparison for Section 5.4 (R1.5, R2.M6, R2.M8):
%     naive batch Tikhonov  (original implementation; exact GCV trace)
%     structured batch      (sparse banded Cholesky; Hutchinson trace)
%     SBE AR(1) / AR(2)
%   for every directional resolution of the M1 study at the reference sea
%   state, using the systems and selected hyperparameters saved by
%   Script 03. Timing is separated from the main runs so that it can be done
%   on an otherwise idle machine, single- and multi-threaded.
%
% Run order: after Script 03 (needs result files with Acell/bcell saved).
%
% Output (diagnostics/03_solve_inverse_problem/manuscript/tables, as Scripts 05-06):
%   S2_table_timing.csv   all methods, grids and thread settings
%   S2_table_timing.tex   single thread: time per evaluation of lambda for
%                         each heading grid, a complete estimate with
%                         lambda selected over the whole grid, and the
%                         memory of one evaluation at the finest grid
%   Memory is counted from the arrays each method holds (whos/nnz), not
%   measured from the process, which MATLAB cannot do per function.
% ==========================================================================

clearvars; close all; clc;

%% Settings
ref_Tp = 9;
ref_U = 0;
n_repeat = 10;
naive_max_Nbeta = 37;      % naive batch becomes infeasible beyond this
thread_settings = [1, maxNumCompThreads];   % single-threaded and default

%% Locate repository root and inputs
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

addpath(fullfile(repo_root, 'src', '03_solve_inverse_problem', 'solvers'));
data_inverse = fullfile(repo_root, 'data', '03_solve_inverse_problem');
results_dir = fullfile(data_inverse, 'results_paper');
table_dir = fullfile(repo_root, 'diagnostics', '03_solve_inverse_problem', 'manuscript', 'tables');
if ~isfolder(table_dir), mkdir(table_dir); end

S = load(fullfile(data_inverse, 'data_inverse_problem_01_settings_default.mat'), 'cfg');
cfg = S.cfg;
opts = default_solver_opts(cfg.solver_opts);
opts.n_timing_repeats = n_repeat;

% REVISION 12: the heading-grid cases of the paper (sections SS/HP; 5, 10
% and 15 deg, spread, 8 modes, SNR 20, mu = 1), first record only.
files = dir(fullfile(results_dir, sprintf('result_*_Tp%02d_U%03d_spread_*.mat', ref_Tp, ref_U)));
pat = sprintf('^result_(SS|HP)_Tp%02d_U%03d_spread_SNR20_Nm08_Nb\\d+_mu1_r01\\.mat$', ref_Tp, ref_U);
files = files(~cellfun(@isempty, regexp({files.name}, pat, 'once')));
if isempty(files)
    error('No heading-grid result files found for Tp=%g, U=%g (record 1).', ref_Tp, ref_U);
end

%% Hardware/software record (report these in the paper)
info = struct();
info.matlab_version = version;
info.computer = computer;
info.max_threads = maxNumCompThreads;
try
    [~, cpu] = system('wmic cpu get name');          % Windows
catch
    cpu = 'unknown';
end
info.cpu = strtrim(cpu);
disp(info);

%% Timing loop
rows = struct([]);
for f = 1:numel(files)
    R = load(fullfile(results_dir, files(f).name), 'result');
    result = R.result;
    if ~isfield(result.inverse, 'Acell')
        warning('%s has no saved Acell; set save_Acell_bcell = true.', files(f).name);
        continue;
    end
    Acell = result.inverse.Acell;
    bcell = result.inverse.bcell;
    Strue = result.truth.sdir_on_inverse_grid;
    K = numel(Acell);
    Nb = size(Acell{1}, 2);

    lam1 = local_get(result, 'tik1', 'gcv', 'lambda');
    lam2 = local_get(result, 'tik2', 'gcv', 'lambda');
    q1 = local_get(result, 'sbe_rw', 'ml', 'q');
    q2 = local_get(result, 'sbe_ar2', 'ml', 'q');

    for nt = thread_settings
        maxNumCompThreads(nt);

        methods = {};
        % --- structured batch -------------------------------------------
        for order = [1 2]
            lam = ifelse(order == 1, lam1, lam2);
            if isnan(lam), continue; end
            t_set = tic; st = prepare_tik_batch_setup(Acell, bcell, order, opts); t_setup = toc(t_set);
            ts = time_repeats(@() solve_tik_batch_from_setup(st, lam, false, false), n_repeat);
            tt = time_repeats(@() solve_tik_batch_from_setup(st, lam, false, true), n_repeat);
            mb = local_mem_structured(st, lam);
            methods(end+1, :) = {sprintf('Tik-%d structured', order), t_setup, ts, tt, mb}; %#ok<AGROW>
        end
        % --- naive batch (original) -------------------------------------
        if Nb <= naive_max_Nbeta
            for order = [1 2]
                lam = ifelse(order == 1, lam1, lam2);
                if isnan(lam), continue; end
                t_set = tic; sn = prepare_tik_batch_setup_naive(Acell, bcell, order); t_setup = toc(t_set);
                ts = time_repeats(@() solve_tik_batch_from_setup_naive(sn, lam, false, false), max(3, round(n_repeat/3)));
                tt = time_repeats(@() solve_tik_batch_from_setup_naive(sn, lam, false, true), 3);
                mb = local_mem_naive(sn, lam);
                methods(end+1, :) = {sprintf('Tik-%d naive', order), t_setup, ts, tt, mb}; %#ok<AGROW>
            end
        end
        % --- SBE ----------------------------------------------------------
        if ~isnan(q1)
            t_set = tic; s1 = prepare_sbe_rw_setup(Acell, bcell, Strue, 1.0, opts); t_setup = toc(t_set);
            ts = time_repeats(@() run_sbe_directional_rw_precomputed(s1, q1, false), n_repeat);
            mb = local_mem_sbe(s1, Nb, K);
            methods(end+1, :) = {'SBE AR(1)', t_setup, ts, ts, mb}; %#ok<AGROW>
        end
        if ~isnan(q2)
            t_set = tic; s2 = prepare_sbe_ar2_setup(Acell, bcell, Strue, 2.0, -1.0, opts); t_setup = toc(t_set);
            ts = time_repeats(@() run_sbe_directional_ar2_precomputed(s2, q2, false), n_repeat);
            mb = local_mem_sbe(s2, 2 * Nb, K);
            methods(end+1, :) = {'SBE AR(2)', t_setup, ts, ts, mb}; %#ok<AGROW>
        end

        for m = 1:size(methods, 1)
            r = struct();
            r.Method = string(methods{m,1});
            r.Nbeta = Nb;
            r.K = K;
            r.Threads = nt;
            r.SetupTime = methods{m,2};
            r.SolveMedian = methods{m,3}.median;
            r.SolveIQR = methods{m,3}.iqr;
            % One hyperparameter evaluation: solve + trace (Tik) or
            % filter + smoother + likelihood (SBE).
            r.EvalMedian = methods{m,4}.median;
            r.EvalIQR = methods{m,4}.iqr;
            % Memory [MB] of the arrays one evaluation works with (see
            % local_mem_*): the method's set-up plus what it builds per lambda.
            r.MemoryMB = methods{m,5};
            rows = [rows; r]; %#ok<AGROW>
            fprintf('%-20s Nb=%4d threads=%2d  solve %.4f s  eval %.4f s  memory %.1f MB\n', ...
                r.Method, Nb, nt, r.SolveMedian, r.EvalMedian, r.MemoryMB);
        end
    end
end
maxNumCompThreads('automatic');

T = struct2table(rows);
T = sortrows(T, {'Threads', 'Method', 'Nbeta'});
writetable(T, fullfile(table_dir, 'S2_table_timing.csv'));
save(fullfile(table_dir, 'S2_table_timing_info.mat'), 'T', 'info');
n_lambda = [numel(cfg.lambda_tik1), numel(cfg.lambda_tik2)];
local_write_timing_tex(T(T.Threads == 1, :), n_lambda, fullfile(table_dir, 'S2_table_timing.tex'));
fprintf('Wrote %s\n', fullfile(table_dir, 'S2_table_timing.csv'));

%% Local helpers
function local_write_timing_tex(T, n_lambda, file)
    % Rows: methods. Columns: one evaluation at a given lambda (solve plus the
    % selection criterion) for each heading grid, and a complete estimate at
    % the finest grid: set-up + one evaluation per lambda of the grid.
    meth = ["SBE AR(1)", "SBE AR(2)", "Tik-1 structured", "Tik-2 structured", ...
            "Tik-1 naive", "Tik-2 naive"];
    lab = ["SBE, first order", "SBE, second order", "Tikhonov, structured, first order", ...
           "Tikhonov, structured, second order", "Tikhonov, naive, first order", ...
           "Tikhonov, naive, second order"];
    nb = unique(T.Nbeta).'; K = T.K(1);
    fid = fopen(file, 'w'); c = onCleanup(@() fclose(fid));
    fprintf(fid, '%% Generated by script_inverse_problem_07_timing_study.m (single thread)\n');
    fprintf(fid, '\\begin{tabular}{@{}l %s ccc@{}}\n\\toprule\n', repmat('c', 1, numel(nb)));
    fprintf(fid, [' & \\multicolumn{%d}{c}{one evaluation, $N_\\beta =$} & set-up & complete estimate & memory \\\\\n' ...
        '\\cmidrule(lr){2-%d}\\cmidrule(lr){%d-%d}\n'], numel(nb), numel(nb) + 1, ...
        numel(nb) + 2, numel(nb) + 4);
    fprintf(fid, 'Method');
    for b = nb, fprintf(fid, ' & %d', b); end
    fprintf(fid, ' & \\multicolumn{3}{c}{$N_\\beta = %d$} \\\\\n\\midrule\n', max(nb));
    for m = 1:numel(meth)
        Tm = T(T.Method == meth(m), :);
        if isempty(Tm), continue; end
        if m == 3 || m == 5, fprintf(fid, '\\addlinespace\n'); end
        fprintf(fid, '%s', lab(m));
        for b = nb
            x = Tm(Tm.Nbeta == b, :);
            if isempty(x), fprintf(fid, ' & --'); else, fprintf(fid, ' & %s', local_t(x.EvalMedian(1))); end
        end
        x = Tm(Tm.Nbeta == max(nb), :);
        order = 1 + contains(meth(m), ["(2)", "-2"]);
        if isempty(x)
            fprintf(fid, ' & -- & -- & -- \\\\\n');
        else
            fprintf(fid, ' & %s & %s & %s \\\\\n', local_t(x.SetupTime(1)), ...
                local_t(x.SetupTime(1) + n_lambda(order) * x.EvalMedian(1)), local_mb(x.MemoryMB(1)));
        end
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fprintf(fid, ['%% K = %d frequency lines; complete estimate = set-up + %d (first order) or %d ' ...
        '(second order) evaluations, one per lambda of the grid\n'], K, n_lambda(1), n_lambda(2));
end

function s = local_mb(x)
    if x < 10, s = sprintf('%.1f MB', x); else, s = sprintf('%.0f MB', x); end
end

function mb = local_mem_structured(st, lam)
    % Set-up (lambda-independent sparse matrices, probes) plus the matrix
    % M(lambda), its Cholesky factor and the two probe blocks of the trace.
    M = st.Cblk + lam * st.Lreg;
    [R, flag, ~] = chol(M, 'vector');          % same ordering as the solver
    if flag ~= 0
        [R, ~, ~] = chol(M + 1e-12 * full(mean(diag(M))) * speye(size(M, 1)), 'vector');
    end
    np = size(st.probes, 2);
    mb = (local_bytes(st) + local_bytes(M) + local_bytes(R) + 2 * 8 * size(M, 1) * np) / 2^20;
end

function mb = local_mem_naive(sn, lam)
    % Set-up plus M(lambda) and the matrix M \ W of the exact GCV trace.
    M = sn.Wbig + lam * sn.Lreg + 1e-12 * speye(size(sn.Wbig, 1));
    H = M \ sn.Wbig;
    mb = (local_bytes(sn) + local_bytes(M) + local_bytes(H)) / 2^20;
end

function mb = local_mem_sbe(setup, Nx, K)
    % Set-up plus what the filter and smoother store for the backward pass:
    % predicted, filtered and smoothed covariances (Nx x Nx x K each) and
    % the three state means (Nx x K each).
    mb = (local_bytes(setup) + 8 * (3 * Nx^2 * K + 3 * Nx * K)) / 2^20;
end

function b = local_bytes(x) %#ok<INUSD>
    w = whos('x'); b = w.bytes;
end

function s = local_t(x)
    if x < 1, s = sprintf('%.0f ms', 1000 * x); else, s = sprintf('%.1f s', x); end
end

function v = local_get(result, solver, mode, field)
    v = NaN;
    if isfield(result.solvers, solver) && isfield(result.solvers.(solver), mode) ...
            && isfield(result.solvers.(solver).(mode), field)
        v = double(result.solvers.(solver).(mode).(field));
    end
end

function out = ifelse(cond, a, b)
    if cond, out = a; else, out = b; end
end
