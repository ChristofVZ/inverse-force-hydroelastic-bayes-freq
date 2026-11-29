% ==========================================================================
% Pipeline 3 — Step 01
%
% File:
%   script_inverse_problem_01_define_settings.m
%
% Purpose:
%   Define paths and common numerical settings for the directional
%   wave-spectrum inverse pipeline.
%
% Run order:
%   01) this script
%   02) script_inverse_problem_02_define_cases.m
%   03) script_inverse_problem_03_solve_cases.m
%
% Inputs:
%   None.
%
% Output:
%   data/03_solve_inverse_problem/
%       data_inverse_problem_01_settings_default.mat
%
% Saved MATLAB variable:
%   cfg
%
% Noise treatments available to Pipeline 3:
%   known_expected
%       Use the exact expected noise covariance saved by Pipeline 2.
%
%   known_sample
%       Use the finite-realization sample noise covariance saved by Pipeline 2.
%
%   heuristic_differences
%       Estimate time-domain noise covariance from first differences of the
%       saved measured time history, then convert it to the frequency-line
%       covariance convention used by Pipeline 2.
%
%   ignored
%       Set Ryy = 0.
% ==========================================================================

%% Housekeeping
clearvars; close all; clc;

fprintf('============================================================\n');
fprintf('SCRIPT 01: define inverse-problem settings\n');
fprintf('============================================================\n');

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
while true
    if isfile(fullfile(repo_root, '.project-root.txt'))
        break;
    end

    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error('Could not find project root above: %s', start_dir);
    end
    repo_root = parent;
end

%% Paths
cfg = struct();
cfg.paths = struct();

cfg.paths.repo_root = repo_root;
cfg.paths.data_beam_model = fullfile(repo_root, 'data', '01_beam_model');
cfg.paths.data_forward_problem = fullfile( ...
    repo_root, 'data', '02_solve_forward_problem');
cfg.paths.data_inverse_problem = fullfile( ...
    repo_root, 'data', '03_solve_inverse_problem');

if ~isfolder(cfg.paths.data_inverse_problem)
    mkdir(cfg.paths.data_inverse_problem);
end

% Pipeline 1 forward operator convention used by the revised Forward Problem.
% sprintf is applied only to the filename, never to a full Windows path.
cfg.paths.forward_operator_filename_pattern = ...
    'data_beam_model_10_forward_operator_U%03d_directional.mat';

cfg.paths.forward_problem_settings_file = fullfile( ...
    cfg.paths.data_forward_problem, ...
    'data_forward_problem_01_settings_default.mat');

cfg.paths.sensor_configs_file = fullfile( ...
    cfg.paths.data_forward_problem, ...
    'data_forward_problem_02_sensor_configs_default.mat');

cfg.paths.settings_output_file = fullfile( ...
    cfg.paths.data_inverse_problem, ...
    'data_inverse_problem_01_settings_default.mat');

%% Structural / inverse-model settings
cfg.Nm_use = 8;
cfg.g = 9.81;

%% Noise-covariance treatment
cfg.noise = struct();
cfg.noise.available_treatments = [ ...
    "known_expected", ...
    "known_sample", ...
    "heuristic_differences", ...
    "ignored" ...
];

% Default used when Script 02 builds the cases.
cfg.noise.default_treatment = "heuristic_differences";

cfg.noise.differences = struct();
cfg.noise.differences.order = 1;
cfg.noise.differences.remove_channel_mean = true;
cfg.noise.differences.average_saved_realizations = true;
cfg.noise.differences.project_to_psd = true;
cfg.noise.differences.notes = [ ...
    "For first differences, R_time_hat = cov(diff(y))/2. ", ...
    "This is exact for temporally white measurement noise when the physical ", ...
    "signal contribution to adjacent-sample differences is negligible." ...
];

%% Solver settings
cfg.solvers = {'ls', 'tik0', 'tik1', 'tik2', 'sbe_rw', 'sbe_ar2'};

cfg.lambda_tik0 = logspace(-24, 4, 28);
cfg.lambda_tik1 = logspace(-24, 8, 28);
cfg.lambda_tik2 = logspace(-24, 10, 28);
% REVISION: the SBE process-noise grids are the Tikhonov grids mapped by
% q = 1/lambda (exact equivalence with unit R). Before, q_grid was
% logspace(-12,4,28), i.e. lambda only in [1e-4, 1e12], so SBE could not
% reach the small lambda values that GCV selects for Tik-1/Tik-2.
cfg.q_grid_rw   = sort(1 ./ cfg.lambda_tik1);   % SBE AR(1) <-> Tik-1
cfg.q_grid_ar2  = sort(1 ./ cfg.lambda_tik2);   % SBE AR(2) <-> Tik-2

% REVISION: solve every method unconstrained. Non-negativity is applied
% afterwards, identically for all methods, in Script 04 (max(S,0)), and
% the negativity of the raw estimates is reported. Clipping inside the
% Kalman filter (the previous default) is no longer used.
cfg.use_nonnegative_clipping = false;

%% REVISION 18: exact q selection, noise model x rule study, adaptive q
% Exact discrepancy: the grid above has ~1.2 decades between points, which
% rounds the discrepancy choice by up to a factor 15. After the grid pick,
% the crossing is found by bisection in log(lambda) between the two grid
% points around it (n_bisect steps; 10 steps -> about 0.001 decades).
% Used for every solver (Tik-0/1/2, SBE AR(1)/AR(2)), so the SBE-Tikhonov
% comparison stays on the same rule.
cfg.selection = struct();
cfg.selection.exact_discrepancy = true;
cfg.selection.n_bisect = 10;

% Noise model x rule study, SBE AR(1) and AR(2) (Script 03, result.noise_study):
%   noise models: equal      Cov(eps_k) = sigma^2 I
%                 sampling   Cov(eps_k) = sigma^2 v_k I, v_k = (tr S_yy,k)^2/(N n_k)
%   rules:        discrepancy (exact, bisection)
%                 likelihood  (profiled, refined by golden-section search)
%   reference:    best q per noise model (oracle, refined)
%   adaptive q_k (AR(1) only): covariance matching (equal weights, from the discrepancy q)
%                 likelihood (sampling-error weights, from the likelihood q)
%                 Both scale the frequency AND heading smoothing (one q_k).
% Bounds: posterior 2-sd coverage of each selected estimate, and Monte
% Carlo propagation of the sampling error (n_mc draws; 0 to skip).
cfg.noise_study = struct();
cfg.noise_study.enable = true;
cfg.noise_study.n_golden = 12;        % golden-section steps (likelihood, best q)
cfg.noise_study.n_mc = 50;            % Monte Carlo draws for the bounds (3 estimates)
cfg.noise_study.window = 9;           % lines in the window of the adaptive q_k
cfg.noise_study.cm_lo = 0.1;          % limits of q_k / q, covariance matching
cfg.noise_study.cm_hi = 1e3;
% REVISION 21: error size used by covariance matching (Section 3,
% Eq. eq:cm). cm_per_line = true (the paper method): the expected sampling
% error of each line, so that q_k is judged against the right noise level
% on every line; stored as adapt_cm, with limits [cm_lo, cmv_hi] q. The
% earlier version, with sigma^2 profiled from the innovations of the
% starting DP-E run, is stored as adapt_cm_prof (limits [cm_lo, cm_hi] q);
% it absorbs the misfit of an over-smoothed start, so its q_k can only
% redistribute the smoothing around the DP-E level.
% cm_sigma2 = "sampling" (test only) uses the mean sampling error instead
% of the profiled sigma^2 in adapt_cm_prof.
cfg.noise_study.cm_sigma2 = "profiled";
cfg.noise_study.cm_per_line = true;
cfg.noise_study.cmv_hi = 1e5;
% REVISION 21: does q_k also scale the smoothing over direction? true: the
% heading smoothing at line k follows q_k (weak where q_k is large, so the
% direction at the spectral peak is poorly constrained); false: the heading
% smoothing stays at the starting q. Applies to adapt_cm (per line).
cfg.noise_study.cm_tie_head = true;    % tested false on 25 Nov: worse (median 1.53 vs 1.23)
cfg.noise_study.ml_grid_rel = logspace(-2, 3, 21);   % candidates q_k / q, likelihood
% REVISION 19: estimation band. Only the lines where the measured response
% clearly exceeds the sensor noise are estimated, tr(S_yy,k - R_k) >
% band_c * tr(R_k) (ratio smoothed over band_window lines; the contiguous
% run around the response peak); the spectrum is zero outside. Above the
% wave band the data are (S_yy - R_hat), slightly negative because R_hat is
% slightly too large, and with A_k ~ 0 a weakly smoothed estimate follows
% them with large negative values. band_c = 0 switches the band off.
% REVISION 20: off. The paper uses covariance matching, which is not
% affected; the band was tested for the likelihood (it removed the negative
% values but made the likelihood choose even weaker smoothing).
cfg.noise_study.band_c = 0;
cfg.noise_study.band_window = 9;

%% REVISION: observation model, shared solver options, inverse model
% Observation covariance used to whiten the systems for ALL solvers:
%   "scalar_heuristic" -> Sigma_k = sigma_k^2 I, sigma_k^2 = ||b_k||^2/(2Ny^2)
%                         (identical to the original SBE weighting)
%   "wishart_diag"     -> variance of an averaged cross-spectral matrix
cfg.observation = struct();
% REVISION 2: "global_scalar" (one variance for all frequencies) is the
% default. Per-frequency weights ("scalar_heuristic", "wishart_diag") give
% noise-dominated lines the same weight as the spectral peak and made the
% reference case unstable. Use Script 08 to compare on your data.
% REVISION 2b: reference-case diagnostics showed that every weighting
% made things worse than no weighting. "none" = the original (unweighted)
% Tikhonov data term, now used by all solvers.
% REVISION 3: "comet" whitens every frequency line with S_hat^(-1/2) from
% both sides (see whiten_inverse_systems.m), so the data error has about
% unit variance on every row and the SBE likelihood is correctly specified.
% Set "none" for the unweighted data term used before. Script 03 writes
% selection_summary_this_run_<model>.csv, so the two can be compared.
% Tested 12 Nov on 4 cases: "comet" made even the oracle error much worse
% (one lambda cannot suit all frequencies once they are weighted by 1/S),
% and the Kalman filter broke down for most q. Kept as an option only.
cfg.observation.model = "none";
cfg.observation.comet_loading = 1e-6;   % diagonal loading of S_hat (x tr/Ny)
cfg.observation.n_averages = 100;   % default N_r; must equal FP01 n_covariance_realizations
                                    % (cases can override it, see the A1 study in Script 02)
cfg.observation.sigma2_floor = 1e-10;

% Shared options for Tikhonov and SBE (see default_solver_opts.m).
cfg.solver_opts = struct();
cfg.solver_opts.p0 = 1e6;                       % P0 = p0*I (paper Eq. 53)
cfg.solver_opts.x0_mode = "zero";               % x0 = 0
cfg.solver_opts.sigma2_floor = cfg.observation.sigma2_floor;
cfg.solver_opts.unit_R = true;                  % systems are whitened
cfg.solver_opts.n_timing_repeats = 10;
cfg.solver_opts.tik_implementation = "structured";  % "naive" for the timing comparison
cfg.solver_opts.tik_trace = "hutchinson";
cfg.solver_opts.n_probe = 30;
cfg.solver_opts.probe_seed = 1;
cfg.solver_opts.tik_initial_prior = true;

% Reduced inverse model. "reduced_Z": H_sub = inv(Z(idx,idx)), i.e. a true
% Nm-mode model as in paper Eq. (10). "submatrix_of_full_H": H_sub =
% H_full(idx,idx), the previous behaviour, which keeps the influence of
% the omitted modes through the full inverse.
cfg.inverse_model = struct();
cfg.inverse_model.truncation = "reduced_Z";

% REVISION 2: fold mirror directions. The beam is symmetric and only
% vertical responses are measured, so beta and 360-beta are not separable.
% The inverse then estimates f(beta) = S(beta) + S(360-beta), beta >= 180.
% Only applied when the inverse grid is symmetric about 180 deg and has
% more than one direction.
% REVISION 3: ON. With Capytaine directional RAOs (Pipeline 1, Script 06b)
% G(beta) = G(360-beta) holds, so beta and 360-beta are not separable from
% vertical responses and the identifiable unknown is the folded spectrum on
% [90, 180] deg. (Folding looked worse earlier only because the synthetic
% RAOs had an artificial left-right difference.)
cfg.inverse_model.fold_mirror_directions = true;

%% Save
save(cfg.paths.settings_output_file, 'cfg', '-v7');

fprintf('\nWrote:\n  %s\n', cfg.paths.settings_output_file);
