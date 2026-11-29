% ==========================================================================
% Pipeline 3 — Step 03
%
% File:
%   script_inverse_problem_03_solve_cases.m
%
% Purpose:
%   Execute the complete directional wave-spectrum inverse pipeline for the
%   cases defined by Script 02:
%
%       1) load the selected Pipeline 1 forward operator,
%       2) load the selected Pipeline 2 measured response covariance data,
%       3) select or estimate the sensor-noise covariance,
%       4) construct the measurement-space inverse model,
%       5) build Acell and bcell,
%       5) call the existing LS, Tikhonov, and SBE solvers,
%       6) compute validation and computational metrics,
%       7) save one result MAT file and diagnostic plots per case.
%
% Role in the pipeline:
%   This is the orchestration script. The numerical heavy lifting remains in
%   the existing solver functions:
%
%       solve_ls_vector_per_freq
%       solve_tik0_vector_per_freq
%       solve_tik_batch_directional_fair
%       solve_sbe_rw_fair
%       solve_sbe_ar2_fair
%
%   Local helper functions in this script only handle file resolution, data
%   normalization, inverse-system assembly, validation, and plotting.
%
%   REVISION 18 (replaces the diagnostic Scripts 09-16, now in archive/):
%     - exact discrepancy choice for every solver (bisection between the
%       two grid points around the crossing; cfg.selection)
%     - noise model x rule study for SBE AR(1) (cfg.noise_study):
%       equal / sampling-error weights x discrepancy / likelihood, best q,
%       adaptive q_k (covariance matching, likelihood), bounds and coverage;
%       stored in result.solvers.sbe_rw.noise_study, collected by Script 04
%
% Run order:
%   01) script_inverse_problem_01_define_settings.m
%   02) script_inverse_problem_02_define_cases.m
%   03) this script
%
% Inputs:
%   data/03_solve_inverse_problem/
%       data_inverse_problem_01_settings_default.mat
%       data_inverse_problem_02_cases_default.mat
%
%   Pipeline 1:
%       data_beam_model_11_forward_operator_Uxxx_directional.mat
%       saved variable: forward
%
%   Pipeline 2:
%       data_forward_problem_02_sensor_configs_default.mat
%       saved variable: sensor_configs
%
%       data_forward_problem_03_response_covariances_default_Uxxx_<case>_<snr>.mat
%       saved variable: truth
%
% Outputs:
%   data/03_solve_inverse_problem/results/
%       result_<case-id>.mat
%
%   diagnostics/03_solve_inverse_problem/<case-id>/
%       spectrum_comparison.png
%       integrated_spectrum_comparison.png
%
% Important assumptions to verify against the actual MAT files:
%   - forward.H_modal_abs_beta is ordered as
%         frequency x direction x response/modal-output x modal-input
%     or frequency x direction x modal-output x modal-input.
%
%   - forward.G_beta_abs is ordered as
%         frequency x direction x modal-input.
%
%   - The measurement operator is either explicitly stored in sensor_configs
%     or can be assembled from displacement/strain channel selections.
%
%   - truth.sdir_true is used only for synthetic validation and for the
%     current oracle tuning metrics required by the existing solver functions.
% ==========================================================================

%% Housekeeping
clearvars; close all; clc;

fprintf('============================================================\n');
fprintf('SCRIPT 03: solve directional inverse-problem cases\n');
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

data_inverse = fullfile(repo_root, 'data', '03_solve_inverse_problem');
fprintf('Project root: %s\n', repo_root);
% REVISION: write to a separate folder so the submitted results are kept
% for comparison (old: 'results'). Point Scripts 04-07 to the same folder.
% REVISION 12: the paper cases (records, sections EQ/HP/SS/RB) get their own
% folders; earlier results and diagnostics are left untouched.
results_dir = fullfile(data_inverse, 'results_paper');
diagnostics_root = fullfile(repo_root, 'diagnostics', ...
    '03_solve_inverse_problem', 'cases_paper');

if ~isfolder(results_dir), mkdir(results_dir); end
if ~isfolder(diagnostics_root), mkdir(diagnostics_root); end

%% Add existing inverse solver/helper directories

inverse_src_candidates = {
    fullfile(repo_root, 'src', '03_solve_inverse_problem', 'solvers')
    fullfile(repo_root, 'src', '03_solve_inverse_problem')
    fullfile(repo_root, 'src', '03_inverse_problem')
    fullfile(repo_root, 'src', 'inverse_problem')
    fullfile(repo_root, 'src')
};

for ip = 1:numel(inverse_src_candidates)
    if isfolder(inverse_src_candidates{ip})
        addpath(inverse_src_candidates{ip});
    end
end
addpath(fullfile(repo_root, 'src', '01_beam_model', 'utils'));   % fcn_encounter_frf (REVISION 6)
rehash path;   % pick up new files in folders already on the path (REVISION 7)
if exist('map_encounter_to_absolute', 'file') ~= 2
    error(['map_encounter_to_absolute.m not found. It should be in ' ...
           'src/03_solve_inverse_problem/solvers. Extract the full code zip ' ...
           'again (all folders), then run: clear functions; rehash']);
end

%% Input files

settings_mat = fullfile(data_inverse, ...
    'data_inverse_problem_01_settings_default.mat');

cases_mat = fullfile(data_inverse, ...
    'data_inverse_problem_02_cases_default.mat');

local_assert_file(settings_mat);
local_assert_file(cases_mat);

S = load(settings_mat, 'cfg');
if ~isfield(S, 'cfg')
    error('Missing variable cfg in %s.', settings_mat);
end
cfg = S.cfg;

S = load(cases_mat, 'cases', 'study_design');
if ~isfield(S, 'cases')
    error('Missing variable cases in %s.', cases_mat);
end
cases = S.cases;

if isfield(S, 'study_design')
    study_design = S.study_design;
else
    study_design = struct();
end

%% Execution controls

% During development:
%   case_indices_to_run = 1;
%
% For the full study:
%   case_indices_to_run = 1:numel(cases);
% REVISION: start with the go/no-go reference case, then run everything.
%   reference case: find(string({cases.id}) == "M1_Tp09_U000_spread_SNR20_Nm08_Nb013")
case_indices_to_run = 1:numel(cases);
overwrite_existing_results = false;
% REVISION 18: a result file is kept only if it carries the variable
% named below (saved next to 'result' by this version); older results are
% recomputed (exact discrepancy, noise model x rule study for AR(1) and
% AR(2)). An interrupted run can simply be restarted. Set to "" to keep
% every existing result.
result_version_tag = "rev18_noise_study_ar1_ar2";   % REVISION 20: the paper results (no band)

% QUICK LOOK: list case IDs here to run only those (and overwrite their old
% results). Leave empty, run_case_ids = strings(0,1), for the full study.
% All case IDs: run Script 02 and type string({cases.id})'.
% QUICK LOOK (REVISION 5): Welch data vs the same cases on snapshot data.
% For the full study use: run_case_ids = strings(0,1);
% REVISION 7: full run (all cases). Results go to results_revision7, so the
% earlier results are not mixed in. Existing results are skipped, so an
% interrupted run can simply be restarted. For a quick look, list case IDs:
%   run_case_ids = ["M2_Tp09_U005_spread_SNR20_Nm08_Nb037", ...];
% REVISION 19 test of the estimation band (five records into results_test):
%   run_case_ids = ["SS_Tp09_U000_spread_SNR20_Nm08_Nb037_mu1_r01", ...
%                   "SS_Tp05_U000_spread_SNR20_Nm08_Nb037_mu1_r01", ...
%                   "HP_Tp09_U000_spread_SNR20_Nm08_Nb013_mu1_r01", ...
%                   "RB_Tp09_U000_spread_SNR30_Nm08_Nb037_mu1_r01", ...
%                   "BM_Tp09_U000_spread_SNR20_Nm08_Nb037_bimodal_mu1_r01"];
run_case_ids = strings(0, 1);
if ~isempty(run_case_ids)
    all_ids = string({cases.id});
    missing_ids = run_case_ids(~ismember(run_case_ids, all_ids));
    if ~isempty(missing_ids)
        error('Unknown case ID(s): %s', strjoin(missing_ids, ', '));
    end
    case_indices_to_run = find(ismember(all_ids, run_case_ids));
    overwrite_existing_results = true;
    % REVISION 19: quick looks go to their own folder, so the full results
    % in results_paper are not overwritten
    results_dir = fullfile(data_inverse, 'results_test');
    if ~isfolder(results_dir), mkdir(results_dir); end
    fprintf('QUICK LOOK: running %d case(s) into %s.\n', numel(case_indices_to_run), results_dir);
end

save_Acell_bcell = true;
save_plots = true;
close_plots_after_save = true;

% Existing fair-comparison functions require one benchmark parameter in
% addition to their full parameter sweep.
lambda_tik1_benchmark = local_geometric_middle(cfg.lambda_tik1);
lambda_tik2_benchmark = local_geometric_middle(cfg.lambda_tik2);
if ~isfield(cfg, 'q_grid_rw') || ~isfield(cfg, 'q_grid_ar2')
    error(['cfg has no q_grid_rw / q_grid_ar2: the settings file is from the old ' ...
           'Script 01. Replace script_inverse_problem_01_define_settings.m with the ' ...
           'new version and run it, then run Script 02, then this script.']);
end
q_rw_benchmark = local_geometric_middle(cfg.q_grid_rw);
% REVISION 18: the settings and the solver files must be the new ones
if ~isfield(cfg, 'noise_study') || ~isfield(cfg, 'selection')
    error(['cfg has no noise_study / selection: run the new Script 01 ' ...
           '(and Script 02) first.']);
end
if cfg.noise_study.enable && (isempty(which('sbe_rw_local_ml')) || ...
        isempty(strfind(fileread(which('run_sbe_rw_adaptive')), 'tie_head')))
    error(['Old solver files on the path: copy solvers/run_sbe_rw_adaptive.m and ' ...
           'solvers/sbe_rw_local_ml.m from the new zip, then: clear functions; rehash']);
end
q_ar2_benchmark = local_geometric_middle(cfg.q_grid_ar2);

%% Load common Pipeline 2 sensor configurations

local_assert_file(cfg.paths.sensor_configs_file);

Ssensor = load(cfg.paths.sensor_configs_file, 'sensor_configs');
if ~isfield(Ssensor, 'sensor_configs')
    error('Missing variable sensor_configs in %s.', ...
        cfg.paths.sensor_configs_file);
end
sensor_configs = Ssensor.sensor_configs;

%% Execute cases

run_summary = repmat(struct(), numel(case_indices_to_run), 1);

% Progress over the runs that still have to be computed (existing results
% are skipped), with an estimate of the time left.
is_new = false(1, numel(case_indices_to_run));
for irun = 1:numel(case_indices_to_run)
    is_new(irun) = overwrite_existing_results || local_needs_run(fullfile(results_dir, ...
        sprintf('result_%s.mat', char(cases(case_indices_to_run(irun)).id))), ...
        result_version_tag);
end
n_new = nnz(is_new); i_new = 0; t_batch = tic;
fprintf('\n%d of %d cases have no result yet and will be computed.\n', ...
    n_new, numel(case_indices_to_run));

for irun = 1:numel(case_indices_to_run)

    icase = case_indices_to_run(irun);

    if icase < 1 || icase > numel(cases)
        error('Requested case index %d is outside 1:%d.', ...
            icase, numel(cases));
    end

    case_cfg = cases(icase);
    case_id = char(case_cfg.id);

    fprintf('\n============================================================\n');
    fprintf('CASE %d / %d\n', irun, numel(case_indices_to_run));
    fprintf('ID          : %s\n', case_id);
    fprintf('Description : %s\n', case_cfg.description);
    fprintf('============================================================\n');

    result_file = fullfile(results_dir, ...
        sprintf('result_%s.mat', case_id));

    if ~overwrite_existing_results && ~local_needs_run(result_file, result_version_tag)
        fprintf('Skipping existing result:\n  %s\n', result_file);

        run_summary(irun).case_index = icase;
        run_summary(irun).case_id = string(case_id);
        run_summary(irun).status = "skipped_existing";
        run_summary(irun).result_file = string(result_file);
        continue;
    end

    t_case = tic;
    i_new = i_new + 1;
    if i_new > 1
        t_left = toc(t_batch) / (i_new - 1) * (n_new - i_new + 1);
        fprintf('>>> NEW RUN %d / %d  (about %.0f min left)\n', i_new, n_new, t_left / 60);
    else
        fprintf('>>> NEW RUN %d / %d\n', i_new, n_new);
    end

    result = struct();
    result.case_index = icase;
    result.case = case_cfg;
    result.status = "started";
    result.files = struct();
    result.dimensions = struct();
    result.timing = struct();
    result.input = struct();
    result.inverse = struct();
    result.truth = struct();
    result.solvers = struct();
    result.metrics = struct();

    try
        % ---------------------------------------------------------------
        % [1] Resolve and load Pipeline 1 forward operator
        % ---------------------------------------------------------------
        fprintf('\n[1/7] Loading Pipeline 1 forward operator...\n');
        t_step = tic;

        forward_filename = sprintf( ...
            cfg.paths.forward_operator_filename_pattern, ...
            round(case_cfg.input.U));

        forward_file = fullfile( ...
            cfg.paths.data_beam_model, ...
            forward_filename);

        local_assert_file(forward_file);

        Sfwd = load(forward_file, 'forward');
        if ~isfield(Sfwd, 'forward')
            error('Missing variable forward in %s.', forward_file);
        end
        forward = Sfwd.forward;

        result.files.forward = string(forward_file);
        result.timing.load_forward = toc(t_step);

        % ---------------------------------------------------------------
        % [2] Resolve and load Pipeline 2 measured covariance data
        % ---------------------------------------------------------------
        fprintf('[2/7] Loading Pipeline 2 measured covariance data...\n');
        t_step = tic;

        response_file = local_resolve_response_file( ...
            cfg.paths.data_forward_problem, case_cfg.input);

        Sresp = load(response_file, 'truth');
        if ~isfield(Sresp, 'truth')
            error('Missing variable truth in %s.', response_file);
        end

        [truth_case, truth_parent] = local_select_truth_case( ...
            Sresp.truth, case_cfg.input);

        % REVISION 5: Welch data: use the effective number of averages
        % (overlapping segments are correlated) in the discrepancy target.
        if isfield(Sresp.truth, 'meta') && isfield(Sresp.truth.meta, 'n_effective_averages')
            case_cfg.input.n_averages_effective = double(Sresp.truth.meta.n_effective_averages);
        end

        % REVISION: check that the file has the requested number of averages.
        if isfield(case_cfg.input, 'n_averages') && isfield(Sresp.truth, 'meta') && ...
                isfield(Sresp.truth.meta, 'n_covariance_realizations') && ...
                double(Sresp.truth.meta.n_covariance_realizations) ~= case_cfg.input.n_averages
            error(['N_r mismatch: case asks for %d averages, file has %d (%s). ' ...
                   'Check cfg.observation.n_averages (Script 01) against ' ...
                   'n_covariance_realizations (FP01).'], ...
                case_cfg.input.n_averages, ...
                Sresp.truth.meta.n_covariance_realizations, response_file);
        end

        % REVISION 6: Welch data are given on their own measurement lines in
        % ENCOUNTER frequency (truth.line_omega). The inverse model is then
        % built on those lines; at U = 0 they equal the absolute grid.
        line_omega = double(forward.omega_abs(:));
        use_lines = isfield(Sresp.truth, 'line_omega');
        if use_lines
            line_omega = double(Sresp.truth.line_omega(:));
        end

        result.files.response_covariance = string(response_file);
        result.timing.load_response = toc(t_step);

        % ---------------------------------------------------------------
        % [3] Collect measurements and measurement operator
        % ---------------------------------------------------------------
        fprintf('[3/7] Collecting measurements and sensor operator...\n');
        t_step = tic;

        % Backward compatibility: older saved case files do not contain
        % inverse.noise_treatment. Use the current settings default in that
        % situation, but rerunning Script 02 is recommended so the choice is
        % recorded explicitly in every case.
        if isfield(case_cfg.inverse, 'noise_treatment') && ...
                ~isempty(case_cfg.inverse.noise_treatment)
            noise_treatment = string(case_cfg.inverse.noise_treatment);
        elseif isfield(cfg, 'noise') && ...
                isfield(cfg.noise, 'default_treatment')
            noise_treatment = string(cfg.noise.default_treatment);
            warning(['Case %s was loaded from an older cases MAT file without ' ...
                     'inverse.noise_treatment. Using cfg.noise.default_treatment=%s. ' ...
                     'Rerun Script 02 to store this choice explicitly.'], ...
                case_cfg.id, noise_treatment);
        else
            noise_treatment = "known_sample";
            warning(['Case %s has no inverse.noise_treatment and the settings ' ...
                     'file has no default. Falling back to known_sample.'], ...
                case_cfg.id);
        end

        [Syy_measured, Ryy_noise, noise_info] = ...
            local_extract_measured_covariances( ...
                truth_case, ...
                line_omega, ...
                noise_treatment, ...
                cfg.noise);

        sensor_cfg = local_select_sensor_config( ...
            sensor_configs, case_cfg.input.sensor_config_index);

        M = local_build_measurement_operator(sensor_cfg, forward, ...
            size(Syy_measured, 1));

        result.input.Syy_measured = Syy_measured;
        result.input.Ryy_noise = Ryy_noise;
        result.input.noise_treatment = noise_treatment;
        result.input.noise_info = noise_info;
        result.input.sensor_config = sensor_cfg;
        result.inverse.measurement_operator = M;
        result.timing.collect_measurements = toc(t_step);

        % ---------------------------------------------------------------
        % [4] Build inverse model and Acell / bcell
        % ---------------------------------------------------------------
        fprintf('[4/7] Building inverse model, Acell, and bcell...\n');
        t_step = tic;

        inverse_model = local_build_inverse_model( ...
            forward, M, case_cfg.inverse, cfg);
        if use_lines
            inverse_model = local_model_to_lines(inverse_model, forward, line_omega);
            fprintf(['    Inverse model on %d encounter-frequency lines (%.3f-%.3f rad/s); ' ...
                     'FRF check at U = 0 grid points: %.1e\n'], numel(line_omega), ...
                line_omega(1), line_omega(end), inverse_model.frf_check);
        end

        [Acell, bcell, system_info] = ...
            local_build_directional_inverse_systems( ...
                inverse_model, ...
                Syy_measured, ...
                Ryy_noise, ...
                truth_case);

        % REVISION: (i) remove the Re/Im redundancy (Hermitian half-
        % vectorisation; Ny^2 rows instead of 2Ny^2, same objective), and
        % (ii) whiten with the observation covariance so that Tikhonov and
        % SBE use the SAME weighting. After this, the SBE uses Sigma_k = I.
        [Acell, bcell, halfvec_info] = hermitian_halfvec_systems(Acell, bcell);

        % REVISION 2: fold beta and 360-beta (port-starboard null space).
        fold_info = [];
        if isfield(cfg.inverse_model, 'fold_mirror_directions') && ...
                cfg.inverse_model.fold_mirror_directions && ...
                numel(inverse_model.beta_deg) > 1
            [Acell, fold_info] = fold_mirror_directions( ...
                Acell, inverse_model.beta_deg);
            inverse_model.beta_deg_unfolded = inverse_model.beta_deg;
            inverse_model.beta_deg = fold_info.beta_deg;
            inverse_model.beta_rad = deg2rad(fold_info.beta_deg);
        end
        system_info.fold = fold_info;
        obs_opts = cfg.observation;
        if isfield(case_cfg.input, 'n_averages')
            obs_opts.n_averages = case_cfg.input.n_averages;   % per-case N_r
        end
        [Acell, bcell, whiten_info] = whiten_inverse_systems( ...
            Acell, bcell, cfg.observation.model, Syy_measured, ...
            obs_opts);
        system_info.halfvec = halfvec_info;
        system_info.whitening = whiten_info;
        system_info.singular_values = local_singular_values(Acell);

        result.inverse.beta_deg = inverse_model.beta_deg;
        result.inverse.beta_rad = inverse_model.beta_rad;
        result.inverse.mode_indices = inverse_model.mode_indices;
        result.inverse.omega_abs = inverse_model.omega_abs;
        result.inverse.valid_mask = inverse_model.valid_mask;
        if isfield(inverse_model, 'frequency_basis')
            result.inverse.frequency_basis = string(inverse_model.frequency_basis);
        else
            result.inverse.frequency_basis = "absolute";
        end
        result.inverse.system_info = system_info;

        if save_Acell_bcell
            result.inverse.Acell = Acell;
            result.inverse.bcell = bcell;
        end

        result.timing.inverse_build = toc(t_step);

        % ---------------------------------------------------------------
        % [5] Prepare synthetic truth on the inverse grid
        % ---------------------------------------------------------------
        fprintf('[5/7] Preparing validation truth on inverse grid...\n');
        t_step = tic;

        if isempty(fold_info)
            Strue = local_extract_truth_on_inverse_grid( ...
                truth_case, truth_parent, ...
                inverse_model.omega_abs, inverse_model.beta_deg);
        else
            % REVISION 2: truth on the unfolded grid, then folded.
            Strue = local_extract_truth_on_inverse_grid( ...
                truth_case, truth_parent, ...
                inverse_model.omega_abs, inverse_model.beta_deg_unfolded);
            Strue = fold_spectrum(Strue, fold_info);
        end

        result.truth.sdir_on_inverse_grid = Strue;

        % REVISION 7: absolute frequency domain. Welch cases are solved for
        % E(omega_e, beta) on encounter lines; the estimates are mapped to
        % S(omega, beta) = E(omega + a omega^2, beta) (1 + 2 a omega) on the
        % absolute grid and scored against the absolute truth. For data on
        % the absolute grid (snapshot cases) the map is the identity.
        result.absolute = local_absolute_setup(inverse_model, forward, ...
            truth_case, truth_parent, Strue, fold_info, use_lines);
        if use_lines
            fprintf(['    Absolute domain: %d frequencies; encounter a = %s; ' ...
                     'map check (truth mapped vs absolute truth) = %.3g\n'], ...
                numel(result.absolute.omega), mat2str(round(result.absolute.a.', 4)), ...
                result.absolute.map_check);
        end
        result.timing.truth_mapping = toc(t_step);

        % ---------------------------------------------------------------
        % [6] Call existing solver functions
        % ---------------------------------------------------------------
        fprintf('[6/7] Running existing inverse solvers...\n');
        t_step_all_solvers = tic;

        solver_names = string(case_cfg.solver.names);

        % REVISION: shared prior/weighting/timing options for all solvers.
        if isfield(cfg, 'solver_opts')
            solver_opts = default_solver_opts(cfg.solver_opts);
        else
            solver_opts = default_solver_opts();
        end
        % REVISION 2: keep the batch operators the exact twins of the SBE
        % process models: rows [-rho, 1] and [r^2, -2r, 1].
        solver_opts.rho = double(case_cfg.solver.sbe_rw_a);
        solver_opts.ar2_r = sqrt(max(-double(case_cfg.solver.sbe_ar2_a2), 0));
        % REVISION 8: smoothness across the (folded) inverse headings.
        solver_opts.mu_beta = 0;
        if isfield(case_cfg.solver, 'mu_beta')
            solver_opts.mu_beta = double(case_cfg.solver.mu_beta);
        end
        solver_opts.beta_deg = double(inverse_model.beta_deg(:));
        % REVISION 10: on a folded grid the 180-deg unknown is S(180) alone,
        % the others are S(beta) + S(360-beta); count 180 twice in the
        % direction penalty so that a smooth sea is not penalised there.
        solver_opts.beta_scale = ones(numel(solver_opts.beta_deg), 1);
        if ~isempty(fold_info)
            solver_opts.beta_scale(abs(solver_opts.beta_deg - 180) < 1e-9) = 2;
        end
        if solver_opts.mu_beta > 0
            fprintf('    Direction smoothing: mu = %g over %d headings.\n', ...
                solver_opts.mu_beta, numel(solver_opts.beta_deg));
        end
        if abs(double(case_cfg.solver.sbe_ar2_a1) - 2*solver_opts.ar2_r) > 1e-12
            warning(['SBE AR(2) coefficients are not of the form (2r, -r^2); ' ...
                     'Tik-2 is then not its exact batch twin.']);
        end
        result.solver_opts = solver_opts;

        for isolver = 1:numel(solver_names)
            solver_name = lower(solver_names(isolver));
            fprintf('\n  Solver: %s\n', solver_name);

            switch solver_name
                case "ls"
                    t_solver = tic;
                    result.solvers.ls = solve_ls_vector_per_freq( ...
                        Acell, bcell, Strue, ...
                        cfg.use_nonnegative_clipping);
                    result.timing.solvers.ls = toc(t_solver);

                case "tik0"
                    t_solver = tic;
                    result.solvers.tik0 = solve_tik0_vector_per_freq( ...
                        Acell, bcell, Strue, ...
                        cfg.lambda_tik0, ...
                        cfg.use_nonnegative_clipping, solver_opts);
                    result.timing.solvers.tik0 = toc(t_solver);

                case "tik1"
                    [result.solvers.tik1, result.timing.solvers.tik1] = ...
                        solve_tik_batch_directional_fair( ...
                            Acell, bcell, Strue, ...
                            1, cfg.lambda_tik1, ...
                            lambda_tik1_benchmark, ...
                            cfg.use_nonnegative_clipping, ...
                            'Tik-1', solver_opts);

                case "tik2"
                    [result.solvers.tik2, result.timing.solvers.tik2] = ...
                        solve_tik_batch_directional_fair( ...
                            Acell, bcell, Strue, ...
                            2, cfg.lambda_tik2, ...
                            lambda_tik2_benchmark, ...
                            cfg.use_nonnegative_clipping, ...
                            'Tik-2', solver_opts);

                case "sbe_rw"
                    [result.solvers.sbe_rw, result.timing.solvers.sbe_rw] = ...
                        solve_sbe_rw_fair( ...
                            Acell, bcell, Strue, ...
                            cfg.q_grid_rw, q_rw_benchmark, ...
                            case_cfg.solver.sbe_rw_a, ...
                            cfg.use_nonnegative_clipping, ...
                            'SBE-RW', solver_opts);

                case "sbe_ar2"
                    [result.solvers.sbe_ar2, result.timing.solvers.sbe_ar2] = ...
                        solve_sbe_ar2_fair( ...
                            Acell, bcell, Strue, ...
                            cfg.q_grid_ar2, q_ar2_benchmark, ...
                            case_cfg.solver.sbe_ar2_a1, ...
                            case_cfg.solver.sbe_ar2_a2, ...
                            cfg.use_nonnegative_clipping, ...
                            'SBE-AR2', solver_opts);

                otherwise
                    error('Unsupported solver name: %s', solver_name);
            end
        end

        result.timing.all_solvers = toc(t_step_all_solvers);

        % REVISION 3: discrepancy-principle selection for every solver,
        % computed after the sweeps (no extra solves). Uses the expected
        % sampling error of the averaged cross-spectra, E||S_hat-S||_F^2 =
        % (tr S)^2 / N_r, so it needs N_r but no noise model fitted to the data.
        result.selection_discrepancy = local_discrepancy_selection( ...
            result, Acell, bcell, Syy_measured, Ryy_noise, case_cfg, cfg);
        % REVISION 18: exact discrepancy choice (bisection between the two
        % grid points around the crossing), for every solver.
        if isfield(cfg, 'selection') && isfield(cfg.selection, 'exact_discrepancy') && ...
                cfg.selection.exact_discrepancy
            t_exact = tic;
            result.selection_discrepancy = local_exact_discrepancy( ...
                result.selection_discrepancy, result, Acell, bcell, Strue, ...
                case_cfg, cfg, solver_opts);
            result.timing.exact_discrepancy = toc(t_exact);
        end

        % Store the discrepancy choice in every solver struct (same form as
        % .gcv / .ml / .oracle), and for the SBE the posterior uncertainty
        % from the RTS smoother at that q. Discrepancy is the PRIMARY
        % data-driven selection in Scripts 04-06.
        result.solvers = local_attach_discrepancy(result, cfg, Acell, bcell, ...
            Strue, case_cfg, solver_opts, inverse_model.beta_rad);

        % REVISION 7: model-consistency check. Does not change any estimate.
        %  misfit_ratio = ||A s_true - b|| / delta. About 1: the inverse
        %    model explains the data to within the sampling error. Clearly
        %    above 1: model error (or a mismatch between forward and inverse).
        %  crime_err_*: oracle error when the data are generated with the
        %    inverse model itself (b = A s_true, no noise): the identifiability
        %    floor of the grid, with no model or sampling error at all.
        n_rep_noisy = 5;
        if isfield(case_cfg.input, 'realization') && case_cfg.input.realization > 0
            n_rep_noisy = 0;          % MC1 realisations: the spread is measured directly
        end
        result.consistency = local_model_consistency(Acell, bcell, Strue, ...
            Syy_measured, Ryy_noise, result.selection_discrepancy.n_averages, ...
            cfg, solver_opts, n_rep_noisy);
        result.absolute = local_absolute_errors(result, cfg);
        % REVISION 18: noise model (equal / sampling-error weights) x rule
        % (discrepancy / likelihood), best q, adaptive q_k, bounds; SBE AR(1).
        % The estimates go to result.solvers.sbe_rw.noise_study.(name) and
        % are collected by Script 04 as extra selection modes of sbe_rw.
        % AR(1): 2 x 2, best q, adaptive q_k; AR(2): 2 x 2 and best q.
        if isfield(cfg, 'noise_study') && cfg.noise_study.enable
            for ns_name = {'sbe_rw', 'sbe_ar2'}
                nsn = ns_name{1};
                if ~isfield(result.solvers, nsn), continue; end
                fprintf('    Noise model x rule study (%s)...\n', nsn);
                t_ns = tic;
                [result.solvers.(nsn).noise_study, result.noise_study.(nsn)] = ...
                    local_noise_study(result, Acell, bcell, Strue, case_cfg, cfg, ...
                        solver_opts, inverse_model.beta_rad, nsn);
                result.timing.(['noise_study_' nsn]) = toc(t_ns);
                NSe = result.solvers.(nsn).noise_study;
                fprintf(['    %s error: best %.3f / %.3f | disc %.3f / %.3f | ml %.3f / %.3f ' ...
                         '(equal / sampling)'], nsn, ...
                    NSe.best_equal.err, NSe.best_sampling.err, NSe.disc_equal.err, ...
                    NSe.disc_sampling.err, NSe.ml_equal.err, NSe.ml_sampling.err);
                if isfield(NSe, 'adapt_cm')
                    fprintf(' | adaptive cm %.3f, ml %.3f', NSe.adapt_cm.err, NSe.adapt_ml.err);
                end
                fprintf(' | %.0f s\n', result.timing.(['noise_study_' nsn]));
            end
        end
        % REVISION 12: Tik-1 vs SBE AR(1) and Tik-2 vs SBE AR(2) at every
        % lambda = 1/q of the sweep (section EQ of the paper).
        result.equivalence = local_equivalence(result, cfg);
        fprintf('    Equivalence (max rel. difference over the sweep): Tik-1/AR(1) %.2e, Tik-2/AR(2) %.2e\n', ...
            result.equivalence.tik1_sbe_rw, result.equivalence.tik2_sbe_ar2);
        fprintf(['    Consistency: truth misfit / sampling error = %.2f; ' ...
                 'inverse crime + sampling error (median of %d, oracle): ' ...
                 'Tik-0 %.3f, Tik-1 %.3f [%.3f-%.3f]\n'], ...
            result.consistency.misfit_ratio, numel(result.consistency.noisy_err_tik1), ...
            median(result.consistency.noisy_err_tik0), median(result.consistency.noisy_err_tik1), ...
            min(result.consistency.noisy_err_tik1), max(result.consistency.noisy_err_tik1));

        % ---------------------------------------------------------------
        % [7] Metrics, plots, and save
        % ---------------------------------------------------------------
        fprintf('\n[7/7] Computing metrics and saving outputs...\n');
        t_step = tic;

        result.dimensions.K = numel(Acell);
        result.dimensions.Nbeta = numel(inverse_model.beta_deg);
        result.dimensions.Ny = size(Syy_measured, 1);
        result.dimensions.Nm_inverse = ...
            numel(inverse_model.mode_indices);

        result.metrics = local_compute_case_metrics( ...
            result, Strue);

        result.status = "completed";
        result.timing.postprocess = toc(t_step);
        result.timing.total = toc(t_case);

        % REVISION 12: quick-look figures for the first record only (the
        % other records would give 6 figures each and add nothing).
        case_plot_dir = fullfile(diagnostics_root, case_id);
        first_record = ~isfield(case_cfg.input, 'realization') || ...
            case_cfg.input.realization <= 1;
        if save_plots && first_record
            if ~isfolder(case_plot_dir), mkdir(case_plot_dir); end
            local_plot_case_results( ...
                result, case_plot_dir, close_plots_after_save, cfg);
        end

        if strlength(result_version_tag) > 0
            V = struct(); V.(char(result_version_tag)) = string(datetime('now'));
            save(result_file, 'result', '-v7.3');
            save(result_file, '-struct', 'V', '-append');   % the version tag
        else
            save(result_file, 'result', '-v7.3');
        end

        sel_table = local_selection_table(result, cfg);
        disp(sel_table);
        if first_record
            if ~isfolder(case_plot_dir), mkdir(case_plot_dir); end
            writetable(sel_table, fullfile(case_plot_dir, 'selection_summary.csv'));
        end
        run_summary(irun).selection_table = sel_table;

        fprintf('\nSaved result:\n  %s\n', result_file);
        fprintf('Total case time: %.3f s\n', result.timing.total);

        run_summary(irun).case_index = icase;
        run_summary(irun).case_id = string(case_id);
        run_summary(irun).status = "completed";
        run_summary(irun).result_file = string(result_file);
        run_summary(irun).total_time = result.timing.total;

    catch ME
        result.status = "failed";
        result.error.identifier = string(ME.identifier);
        result.error.message = string(ME.message);
        result.error.stack = ME.stack;
        result.timing.total = toc(t_case);

        failed_file = fullfile(results_dir, ...
            sprintf('result_%s_FAILED.mat', case_id));
        save(failed_file, 'result', '-v7.3');

        run_summary(irun).case_index = icase;
        run_summary(irun).case_id = string(case_id);
        run_summary(irun).status = "failed";
        run_summary(irun).result_file = string(failed_file);
        run_summary(irun).error_message = string(ME.message);

        warning('Case %s failed: %s', case_id, ME.message);
    end
end

%% Combined selection table for all cases in this run
all_sel = table();
for irun = 1:numel(run_summary)
    if isfield(run_summary, 'selection_table') && ~isempty(run_summary(irun).selection_table)
        T = run_summary(irun).selection_table;
        T = addvars(T, repmat(run_summary(irun).case_id, height(T), 1), ...
            'Before', 1, 'NewVariableNames', 'CaseID');
        all_sel = [all_sel; T]; %#ok<AGROW>
    end
end
if ~isempty(all_sel)
    fprintf('\n=== Hyperparameter selection, all cases in this run ===\n');
    disp(all_sel);
    % File name carries the observation model, so runs with "none" and
    % "comet" can be compared side by side.
    sel_csv = fullfile(diagnostics_root, sprintf('selection_summary_this_run_%s.csv', ...
        char(cfg.observation.model)));
    writetable(all_sel, sel_csv);
    fprintf('Written: %s\n', sel_csv);
end

%% Save run summary

summary_file = fullfile(results_dir, ...
    'data_inverse_problem_03_run_summary.mat');

save(summary_file, ...
    'run_summary', 'case_indices_to_run', 'study_design', '-v7');

fprintf('\n============================================================\n');
fprintf('SCRIPT 03 COMPLETE\n');
fprintf('Run summary:\n  %s\n', summary_file);
fprintf('============================================================\n');

%% Local helpers

function tf = local_needs_run(f, tag)
    % REVISION 18: no result yet, or a result without the version tag
    tf = ~isfile(f);
    if ~tf && strlength(string(tag)) > 0
        vars = whos('-file', f);
        tf = ~ismember(char(tag), {vars.name});
    end
end

function local_assert_file(p)
    if ~isfile(p)
        error('Missing required file: %s', p);
    end
end

function x = local_geometric_middle(grid)
    grid = double(grid(:));
    if isempty(grid) || any(grid <= 0)
        error('Benchmark grid must contain positive values.');
    end
    x = exp(mean(log([grid(1), grid(end)])));
end

function response_file = local_resolve_response_file(data_dir, input_cfg)
    % Resolve the Pipeline 2 response-covariance file deterministically from
    % the case metadata. Do not search all files and infer matches from truth
    % metadata, because not every MAT file repeats Tp / sea type / SNR fields
    % in a consistent location.

    U_token = sprintf('U%03d', round(input_cfg.U));
    Tp_token = sprintf('Tp%gs', input_cfg.Tp);
    if isfield(input_cfg, 'sea_name') && strlength(string(input_cfg.sea_name)) > 0
        Tp_token = char(input_cfg.sea_name);           % REVISION 17: e.g. "Bimodal"
    end

    switch lower(string(input_cfg.sea_type))
        case {"single", "unidirectional", "unidir"}
            sea_token = 'unidirectional';

        case {"spread", "multidirectional", "multidir"}
            sea_token = 'multidirectional';

        otherwise
            error('Unsupported sea_type: %s', input_cfg.sea_type);
    end

    if isinf(input_cfg.snr_db)
        snr_token = 'SNRinf';
    elseif isnan(input_cfg.snr_db)
        error(['input.snr_db is NaN. Set study_design.reference_snr_db in ' ...
               'Script 02 to one of the Pipeline 2 SNR values before running ' ...
               'Script 03.']);
    else
        snr_token = sprintf('SNR%03gdB', input_cfg.snr_db);
    end

    % REVISION: files for a non-default number of averages N_r carry the
    % suffix _Nr### (see FP01 n_covariance_realizations_list).
    nr_token = '';
    if isfield(input_cfg, 'n_averages') && isfield(input_cfg, 'n_averages_default') && ...
            input_cfg.n_averages ~= input_cfg.n_averages_default
        nr_token = sprintf('_Nr%03d', round(input_cfg.n_averages));
    end

    % REVISION 5: Welch data sets carry "_welch" before the N_r suffix.
    welch_token = '';
    if isfield(input_cfg, 'data_model') && string(input_cfg.data_model) == "welch"
        welch_token = '_welch';
    end

    % REVISION 7: extra realisations (MC1 study) carry _r01 .. _rNN.
    rz_token = '';
    if isfield(input_cfg, 'realization') && input_cfg.realization > 0
        rz_token = sprintf('_r%02d', round(input_cfg.realization));
    end

    filename = sprintf( ...
        'data_forward_problem_03_response_covariances_default_%s_%s_%s_%s%s%s%s.mat', ...
        U_token, Tp_token, sea_token, snr_token, welch_token, nr_token, rz_token);

    response_file = fullfile(data_dir, filename);

    if ~isfile(response_file)
        error(['Expected Pipeline 2 response file was not found:%s' ...
               'Resolved from Tp=%g, U=%g, sea_type=%s, SNR=%g dB.'], ...
            response_file, input_cfg.Tp, input_cfg.U, ...
            input_cfg.sea_type, input_cfg.snr_db);
    end
end

function [truth_case, truth_parent] = ...
    local_select_truth_case(truth, input_cfg)

    truth_parent = truth;

    if isfield(truth, 'truth_cases') && ~isempty(truth.truth_cases)
        idx = input_cfg.sensor_config_index;

        if idx > numel(truth.truth_cases)
            error(['sensor_config_index=%d exceeds the number of truth_cases ' ...
                   '(%d).'], idx, numel(truth.truth_cases));
        end

        truth_case = truth.truth_cases(idx);
    else
        truth_case = truth;
    end
end

function [Syy, Ryy, info] = local_extract_measured_covariances( ...
    truth_case, omega_abs, treatment, noise_cfg)
    % Select or estimate the noise covariance used by the inverse problem.

    if ~isfield(truth_case, 'Syy_measured')
        error('Selected truth case is missing Syy_measured.');
    end

    Syy = complex(truth_case.Syy_measured);
    treatment = lower(string(treatment));

    info = struct();
    info.treatment = treatment;
    info.source = "";
    info.time_covariance_estimate = [];
    info.fs = NaN;

    switch treatment
        case "known_expected"
            if ~isfield(truth_case, 'Ryy_noise_expected')
                error(['Noise treatment known_expected requires ' ...
                       'truth_case.Ryy_noise_expected. Rerun revised FP03.']);
            end
            Ryy = complex(truth_case.Ryy_noise_expected);
            info.source = "truth_case.Ryy_noise_expected";

        case "known_sample"
            if isfield(truth_case, 'Ryy_noise_sample')
                Ryy = complex(truth_case.Ryy_noise_sample);
                info.source = "truth_case.Ryy_noise_sample";
            elseif isfield(truth_case, 'Ryy_noise')
                Ryy = complex(truth_case.Ryy_noise);
                info.source = "truth_case.Ryy_noise";
            else
                error(['Noise treatment known_sample requires ' ...
                       'Ryy_noise_sample or Ryy_noise.']);
            end

        case "heuristic_differences"
            if ~isfield(truth_case, 'time_series') || ...
                    isempty(truth_case.time_series) || ...
                    ~isfield(truth_case.time_series, 'y_measured')
                error(['Noise treatment heuristic_differences requires saved ' ...
                       'truth_case.time_series.y_measured. Enable time-series ' ...
                       'storage in Forward Problem Script 01 and rerun FP03.']);
            end

            ts = truth_case.time_series;
            if ~isfield(ts, 'fs') || ~(isfinite(ts.fs) && ts.fs > 0)
                error('Saved time series is missing a valid sampling frequency fs.');
            end

            [Rtime, diff_info] = local_estimate_noise_time_covariance_differences( ...
                ts.y_measured, noise_cfg.differences);

            Ryy = local_time_covariance_to_line_covariance( ...
                Rtime, double(ts.fs), double(omega_abs(:)));

            info.source = "first differences of time_series.y_measured";
            info.time_covariance_estimate = Rtime;
            info.fs = double(ts.fs);
            info.differences = diff_info;

            if isfield(truth_case, 'noise_time_variance')
                info.true_equal_channel_time_variance = ...
                    double(truth_case.noise_time_variance);
                info.estimated_mean_time_variance = ...
                    real(trace(Rtime)) / size(Rtime,1);
            end

        case "ignored"
            Ryy = complex(zeros(size(Syy)), 0.0);
            info.source = "zero covariance";

        otherwise
            error('Unsupported inverse noise treatment: %s', treatment);
    end

    if ~isequal(size(Syy), size(Ryy))
        error('Syy_measured and selected/estimated Ryy have different sizes.');
    end

    if ndims(Syy) ~= 3 || size(Syy,1) ~= size(Syy,2)
        error('Expected Syy_measured to have size Ny x Ny x K.');
    end

    % Quantify the heuristic against synthetic truth when available. These
    % values are diagnostics only and are not used by the inverse solver.
    if isfield(truth_case, 'Ryy_noise_expected')
        info.relative_error_vs_expected = local_relative_covariance_error( ...
            Ryy, complex(truth_case.Ryy_noise_expected));
    else
        info.relative_error_vs_expected = NaN;
    end

    if isfield(truth_case, 'Ryy_noise_sample')
        info.relative_error_vs_sample = local_relative_covariance_error( ...
            Ryy, complex(truth_case.Ryy_noise_sample));
    else
        info.relative_error_vs_sample = NaN;
    end
end

function [Rtime, info] = ...
    local_estimate_noise_time_covariance_differences(y_measured, options)
    % y_measured may be [Nt x Ny] or [Nt x Ny x Nreal].
    Y = double(y_measured);

    if ndims(Y) == 2
        Y = reshape(Y, size(Y,1), size(Y,2), 1);
    elseif ndims(Y) ~= 3
        error('time_series.y_measured must have size Nt x Ny x Nreal.');
    end

    Nt = size(Y,1);
    Ny = size(Y,2);
    Nr = size(Y,3);

    if Nt < 3
        error('At least three time samples are required for differences.');
    end

    order = double(options.order);
    if order ~= 1
        error(['Only first differences are currently implemented because ' ...
               'their white-noise covariance scaling is exactly 2.']);
    end

    Rsum = zeros(Ny, Ny);

    for ir = 1:Nr
        Yr = Y(:,:,ir);

        if isfield(options, 'remove_channel_mean') && ...
                options.remove_channel_mean
            Yr = Yr - mean(Yr, 1);
        end

        dY = diff(Yr, 1, 1);
        Rsum = Rsum + cov(dY, 1) ./ 2;
    end

    Rtime = Rsum ./ Nr;
    Rtime = (Rtime + Rtime') ./ 2;

    if isfield(options, 'project_to_psd') && options.project_to_psd
        [V,D] = eig(Rtime, 'vector');
        D = max(real(D), 0);
        Rtime = V * diag(D) * V';
        Rtime = real((Rtime + Rtime') ./ 2);
    end

    info = struct();
    info.method = "first_differences";
    info.scaling = "cov(diff(y),1)/2";
    info.n_time_samples = Nt;
    info.n_channels = Ny;
    info.n_saved_realizations = Nr;
    info.signal_contamination_note = [ ...
        "The estimate is upward biased when the physical response contributes ", ...
        "non-negligible adjacent-sample differences." ...
    ];
end

function Ryy = local_time_covariance_to_line_covariance(Rtime, fs, omega_abs)
    % Pipeline 2 uses positive-frequency complex line covariances. For white
    % time-domain noise with covariance Rtime:
    %
    %   S_n(omega) = Rtime/(pi*fs)
    %   Ryy(:,:,k) = 2*S_n(omega_k)*DeltaOmega_k.

    domega = local_grid_spacing(omega_abs);
    Ny = size(Rtime,1);
    K = numel(omega_abs);

    Ryy = complex(zeros(Ny, Ny, K), 0.0);

    for k = 1:K
        Ryy(:,:,k) = ...
            (2 * domega(k) / (pi * fs)) .* Rtime;
    end
end

function e = local_relative_covariance_error(A, B)
    numerator = 0;
    denominator = 0;

    for k = 1:size(A,3)
        numerator = numerator + norm(A(:,:,k) - B(:,:,k), 'fro')^2;
        denominator = denominator + norm(B(:,:,k), 'fro')^2;
    end

    e = sqrt(numerator / max(denominator, eps));
end


function sensor_cfg = local_select_sensor_config(sensor_configs, idx)
    if idx < 1 || idx > numel(sensor_configs)
        error('sensor_config_index=%d exceeds sensor_configs length %d.', ...
            idx, numel(sensor_configs));
    end
    sensor_cfg = sensor_configs(idx);
end

function M = local_build_measurement_operator(sensor_cfg, ~, Ny)
    % Sensor configurations generated by Forward Problem Script 02 store the
    % full measurement-selection matrix explicitly as sensor_cfg.S.

    if ~isfield(sensor_cfg, 'S') || isempty(sensor_cfg.S)
        error('Selected sensor configuration is missing the explicit matrix S.');
    end

    M = double(sensor_cfg.S);

    if size(M,1) ~= Ny
        error(['sensor_cfg.S has %d rows, but measured Syy has Ny=%d.'], ...
            size(M,1), Ny);
    end
end


function model = local_build_inverse_model(forward, M, inverse_cfg, cfg)
    required = {'omega_abs', 'beta_deg', ...
        'omega_enc_abs_beta', ...
        'H_modal_abs_beta', 'G_beta_abs', ...
        'Phi_disp', 'Phi_strain'};

    for i = 1:numel(required)
        if ~isfield(forward, required{i})
            error('forward is missing required field: %s', required{i});
        end
    end

    omega_abs = double(forward.omega_abs(:));
    beta_forward = double(forward.beta_deg(:));
    beta_inverse = double(inverse_cfg.beta_deg(:));
    mode_indices = double(inverse_cfg.mode_indices(:));

    beta_idx = zeros(numel(beta_inverse),1);
    for j = 1:numel(beta_inverse)
        [distance, idx] = min(abs(beta_forward - beta_inverse(j)));
        if distance > 1e-8
            error(['Inverse beta %.12g deg is not present in the forward ' ...
                   'beta grid. Add interpolation deliberately if needed.'], ...
                beta_inverse(j));
        end
        beta_idx(j) = idx;
    end

    H = forward.H_modal_abs_beta;
    G = forward.G_beta_abs;

    if size(H,1) ~= numel(omega_abs) || ...
            size(G,1) ~= numel(omega_abs)
        error('Forward H/G frequency dimensions do not match omega_abs.');
    end

    if size(H,2) ~= numel(beta_forward) || ...
            size(G,2) ~= numel(beta_forward)
        error('Forward H/G direction dimensions do not match beta_deg.');
    end

    if max(mode_indices) > size(G,3)
        error('Requested inverse mode exceeds size(forward.G_beta_abs,3).');
    end

    if size(H,3) < max(mode_indices) || size(H,4) < max(mode_indices)
        error(['Requested inverse mode exceeds the modal dimensions of ' ...
               'forward.H_modal_abs_beta.']);
    end

    if size(forward.Phi_disp,2) < max(mode_indices)
        error('Requested inverse mode exceeds size(forward.Phi_disp,2).');
    end

    if size(forward.Phi_strain,2) < max(mode_indices)
        error('Requested inverse mode exceeds size(forward.Phi_strain,2).');
    end

    if ~isequal(size(forward.omega_enc_abs_beta,1), numel(omega_abs)) || ...
            ~isequal(size(forward.omega_enc_abs_beta,2), numel(beta_forward))
        error('forward.omega_enc_abs_beta dimensions do not match omega/beta grids.');
    end

    model = struct();
    model.omega_abs = omega_abs;
    model.beta_deg = beta_inverse;
    model.beta_rad = deg2rad(beta_inverse);
    model.beta_indices = beta_idx;
    model.mode_indices = mode_indices;
    model.M = M;
    model.omega_enc_abs_beta = double(forward.omega_enc_abs_beta);
    model.H_modal_abs_beta = H;
    model.G_beta_abs = G;
    model.Phi_disp = double(forward.Phi_disp);
    model.Phi_strain = double(forward.Phi_strain);

    % REVISION: what is needed to rebuild a reduced or perturbed modal FRF
    % from the stored full FRF, without rerunning any hydrodynamics.
    if nargin < 4 || ~isfield(cfg, 'inverse_model')
        model.truncation = "submatrix_of_full_H";
    else
        model.truncation = string(cfg.inverse_model.truncation);
    end

    if isfield(inverse_cfg, 'model_error') && ~isempty(inverse_cfg.model_error)
        model.model_error = inverse_cfg.model_error;
    else
        model.model_error = struct('name', "none", 'added_mass_scale', 1, ...
            'damping_scale', 1, 'flex_stiffness_scale', 1, ...
            'excitation_scale', 1, 'sensor_shift_m', 0);
    end

    needs_rebuild = model.truncation == "reduced_Z" || ...
        model.model_error.added_mass_scale ~= 1 || ...
        model.model_error.damping_scale ~= 1 || ...
        model.model_error.flex_stiffness_scale ~= 1;
    model.needs_frf_rebuild = needs_rebuild;

    if needs_rebuild
        for f = {'Mr', 'Cr', 'Kr', 'Kh'}
            if ~isfield(forward, f{1})
                error(['forward.%s is needed to rebuild the inverse FRF ' ...
                       '(reduced_Z truncation or model-error case).'], f{1});
            end
        end
        model.Mr = double(forward.Mr(:));
        model.Cr = double(forward.Cr(:));
        model.Kr = double(forward.Kr(:));
        model.Kh = double(forward.Kh);
    end

    % Sensor placement error: shift every mode shape along x.
    if model.model_error.sensor_shift_m ~= 0
        if ~isfield(forward, 'xn') || numel(forward.xn) ~= size(model.Phi_disp,1)
            error(['A sensor shift needs forward.xn with one entry per row ' ...
                   'of Phi_disp.']);
        end
        xn = double(forward.xn(:));
        model.Phi_disp = interp1(xn, model.Phi_disp, ...
            xn + model.model_error.sensor_shift_m, 'pchip', 'extrap');
        if isfield(forward, 'x_elem') && ...
                numel(forward.x_elem) == size(model.Phi_strain,1)
            xe = double(forward.x_elem(:));
            model.Phi_strain = interp1(xe, model.Phi_strain, ...
                xe + model.model_error.sensor_shift_m, 'pchip', 'extrap');
        end
    end

    if isfield(forward, 'valid_enc_abs_beta')
        model.valid_mask = logical( ...
            forward.valid_enc_abs_beta(:, beta_idx));
    else
        model.valid_mask = true(numel(omega_abs), numel(beta_inverse));
    end
end

function model = local_model_to_lines(model, forward, lines)
    % REVISION 6: inverse model on the measurement lines in encounter
    % frequency. For every inverse heading the FRF is rebuilt exactly at the
    % line frequency omega_e (fcn_encounter_frf), and the excitation G is
    % taken at the absolute frequency omega(omega_e, beta) of that heading.
    % The unknown is then the encounter-domain spectrum E(omega_e, beta);
    % E d omega_e = S d omega. Lines whose absolute frequency falls outside
    % the forward grid carry no wave energy and are marked invalid.
    om = double(forward.omega_abs(:));
    lines = double(lines(:));
    Nl = numel(lines);
    Nb = numel(model.beta_deg);
    tab = fcn_encounter_frf('tables', forward);
    Hl = fcn_encounter_frf('frf', tab, lines);           % [Nl x Nm x Nm]
    Nm = size(Hl, 2);
    Gf = model.G_beta_abs;
    Hn = complex(zeros(Nl, Nb, Nm, Nm), 0);
    Gn = complex(zeros(Nl, Nb, size(Gf, 3)), 0);
    valid = false(Nl, Nb);
    chk = 0;
    enc_a = zeros(Nb, 1);
    for j = 1:Nb
        jf = model.beta_indices(j);
        xe_j = double(forward.omega_enc_abs_beta(:, jf));
        ok_j = isfinite(xe_j) & om > 0;
        enc_a(j) = median((xe_j(ok_j) - om(ok_j)) ./ om(ok_j).^2);   % as fcn_encounter_frf
        if abs(enc_a(j)) < 1e-12, enc_a(j) = 0; end
        r = fcn_encounter_frf('absolute', forward, jf, lines);
        w = r{1};
        tol = 1e-9 * max(om);
        in = w >= om(1) - tol & w <= om(end) + tol;
        wq = min(max(w, om(1)), om(end));
        Gr = reshape(Gf(:, jf, :), numel(om), []);
        Gq = interp1(om, real(Gr), wq, 'makima') + 1i*interp1(om, imag(Gr), wq, 'makima');
        Gn(:, j, :) = reshape(Gq, Nl, 1, []);
        Hn(:, j, :, :) = reshape(Hl, Nl, 1, Nm, Nm);
        valid(:, j) = in;
        % Check: where a line coincides with a stored encounter frequency
        % (always at U = 0), the rebuilt FRF must equal the stored one.
        xe = double(forward.omega_enc_abs_beta(:, jf));
        [d, ix] = min(abs(xe - lines.'), [], 1);
        hit = find(d < 1e-9);
        for h = hit(:).'
            Hs = reshape(model.H_modal_abs_beta(ix(h), jf, :, :), Nm, Nm);
            chk = max(chk, norm(reshape(Hl(h, :, :), Nm, Nm) - Hs) / max(norm(Hs), realmin));
        end
    end
    model.omega_abs = lines;          % line frequencies (encounter domain)
    model.frequency_basis = "encounter";
    model.H_modal_abs_beta = Hn;
    model.G_beta_abs = Gn;
    model.omega_enc_abs_beta = repmat(lines, 1, Nb);
    model.beta_indices = (1:Nb).';
    model.valid_mask = valid;
    model.frf_check = chk;
    model.encounter_a = enc_a;        % omega_e = omega + a omega^2, per heading
end

function [Acell, bcell, info] = ...
    local_build_directional_inverse_systems(model, Syy, Ryy, truth_case)
    % Build the inverse operator from the retained modal subspace.
    %
    % Pipeline 2 generated the selected-sensor transfer vector as
    %
    %   q_kj = H_modal(k,j,:,:) * G_beta(k,j,:)
    %
    %   y_full,kj = [ ...
    %       -omega_enc(k,j)^2 * Phi_disp * q_kj;
    %        Phi_strain * q_kj ]
    %
    %   T_sensor,kj = S * y_full,kj
    %
    % For a truncated inverse model, all modal quantities must be restricted
    % consistently:
    %
    %   Hsub = H_modal(idx,idx)
    %   Gsub = G_beta(idx)
    %   qsub = Hsub * Gsub
    %
    % and only the corresponding mode-shape columns may be used.

    omega = model.omega_abs(:);
    beta = model.beta_rad(:);

    K = numel(omega);
    Nb = numel(beta);
    Ny = size(Syy,1);
    idx_modes = model.mode_indices(:);

    if size(Syy,3) ~= K
        error(['Measured covariance has K=%d frequency bins, while the ' ...
               'forward operator has K=%d. Frequency-grid alignment or ' ...
               'restriction must be added explicitly.'], size(Syy,3), K);
    end

    domega = local_grid_spacing(omega);

    % A one-direction inverse case solves for the 1-D wave spectrum directly.
    % Therefore, use unit directional weight rather than inferring a fictitious
    % one-bin directional width.
    if Nb == 1
        dbeta = 1;
    else
        dbeta = local_grid_spacing(beta);
    end

    Phi_disp_sub = model.Phi_disp(:, idx_modes);
    Phi_strain_sub = model.Phi_strain(:, idx_modes);

    Ndisp = size(Phi_disp_sub,1);
    Nstrain = size(Phi_strain_sub,1);

    if size(model.M,2) ~= Ndisp + Nstrain
        error(['sensor_cfg.S has %d columns, but the full measurement vector ' ...
               'requires Ndisp+Nstrain=%d+%d=%d entries.'], ...
            size(model.M,2), Ndisp, Nstrain, Ndisp + Nstrain);
    end

    Acell = cell(K,1);
    bcell = cell(K,1);
    rank_A = zeros(K,1);
    condition_A = inf(K,1);

    % Full-order consistency diagnostic only. Never use stored T to construct
    % the truncated inverse operator.
    stored_T_available = isfield(truth_case, 'T_sensor_unit') && ...
        ~isempty(truth_case.T_sensor_unit);

    all_forward_modes = (1:size(model.G_beta_abs,3)).';
    compare_stored_T = stored_T_available && ...
        isequal(idx_modes, all_forward_modes) && ...
        ~isfield(model, 'frequency_basis');   % not on remapped (encounter) lines

    if compare_stored_T
        T_stored = complex(truth_case.T_sensor_unit);
        comparison_num = 0;
        comparison_den = 0;
    else
        T_stored = [];
        comparison_num = NaN;
        comparison_den = NaN;
    end

    for k = 1:K
        Ak = zeros(2*Ny*Ny, Nb);

        for j = 1:Nb
            if ~model.valid_mask(k,j)
                continue;
            end

            jf = model.beta_indices(j);

            Hfull = squeeze(model.H_modal_abs_beta(k,jf,:,:));
            Gfull = squeeze(model.G_beta_abs(k,jf,:));

            if ~ismatrix(Hfull)
                error('Expected H_modal_abs_beta(k,j,:,:) to reduce to a matrix.');
            end

            if size(Hfull,1) < max(idx_modes) || ...
                    size(Hfull,2) < max(idx_modes)
                error(['H_modal_abs_beta(k,j,:,:) has size %s and cannot ' ...
                       'support requested inverse modes %s.'], ...
                    mat2str(size(Hfull)), mat2str(idx_modes.'));
            end

            Gfull = Gfull(:);
            if numel(Gfull) < max(idx_modes)
                error(['G_beta_abs(k,j,:) has %d entries and cannot support ' ...
                       'requested inverse modes %s.'], ...
                    numel(Gfull), mat2str(idx_modes.'));
            end

            omega_enc_kj = model.omega_enc_abs_beta(k,jf);
            if ~isfinite(omega_enc_kj)
                continue;
            end

            % REVISION: reduced and/or perturbed modal FRF, rebuilt from the
            % stored full FRF (no hydrodynamic recomputation).
            Hsub = local_inverse_modal_frf(Hfull, omega_enc_kj, ...
                idx_modes, model);
            Gsub = model.model_error.excitation_scale * Gfull(idx_modes);

            qsub = Hsub * Gsub;

            disp_response = ...
                -(omega_enc_kj^2) .* (Phi_disp_sub * qsub);

            strain_response = Phi_strain_sub * qsub;

            y_full = [disp_response; strain_response];
            Tkj = model.M * y_full;
            Tkj = Tkj(:);

            if numel(Tkj) ~= Ny
                error(['Rebuilt transfer vector has %d entries, but measured ' ...
                       'covariance requires Ny=%d.'], numel(Tkj), Ny);
            end

            if compare_stored_T && jf <= size(T_stored,2)
                Tref = squeeze(T_stored(k,jf,:));
                comparison_num = ...
                    comparison_num + norm(Tkj - Tref(:))^2;
                comparison_den = ...
                    comparison_den + norm(Tref(:))^2;
            end

            Acal = 2 * domega(k) * dbeta(j) * (Tkj * Tkj');
            avec = Acal(:);

            Ak(:,j) = [real(avec); imag(avec)];
        end

        Bk = Syy(:,:,k) - Ryy(:,:,k);
        bvec = Bk(:);

        Acell{k} = Ak;
        bcell{k} = [real(bvec); imag(bvec)];

        rank_A(k) = rank(Ak);

        svals = svd(Ak, 'econ');
        if ~isempty(svals) && svals(end) > 0
            condition_A(k) = svals(1) / svals(end);
        end
    end

    if compare_stored_T
        stored_T_rel_error = sqrt( ...
            comparison_num / max(comparison_den, eps));
    else
        stored_T_rel_error = NaN;
    end

    info = struct();
    info.operator_source = ...
        "retained_modal_subspace_with_mode_shapes_and_encounter_acceleration";
    info.used_stored_T_sensor_unit_for_inverse = false;
    info.stored_T_sensor_unit_available = stored_T_available;
    info.full_order_relative_error_vs_stored_T = stored_T_rel_error;
    info.mode_indices = idx_modes;
    info.delta_omega = domega;
    info.delta_beta = dbeta;
    info.rank_A = rank_A;
    info.condition_A = condition_A;
    info.mean_rank = mean(rank_A);

    finite_cond = condition_A(isfinite(condition_A));
    if isempty(finite_cond)
        info.median_condition = Inf;
    else
        info.median_condition = median(finite_cond);
    end
end

function Hsub = local_inverse_modal_frf(Hfull, omega_e, idx_modes, model)
    % REVISION: modal FRF used by the inverse model.
    %
    % The stored full FRF is H = Z^-1 with (fcn_compute_frf_modal)
    %   Z = -w^2 (Mr + Mh) + i w (Cr + Ch) + (Kr + Kh),   w = omega_e.
    % Mr, Cr, Kr are diagonal (dry modal) and Kh is constant, so the
    % hydrodynamic part follows exactly from the stored H:
    %   Zh = Z - (-w^2 Mr + i w Cr + Kr + Kh) = -w^2 Mh + i w Ch,
    %   Mh = -real(Zh)/w^2,   Ch = imag(Zh)/w.
    % A perturbed model rescales Mh, Ch and Kr and is inverted again.
    % "reduced_Z" inverts only the retained block, Z(idx,idx), which is the
    % Nm-mode model of paper Eq. (10). "submatrix_of_full_H" keeps the
    % previous behaviour, H(idx,idx).

    if ~model.needs_frf_rebuild
        Hsub = Hfull(idx_modes, idx_modes);
        return;
    end

    w = omega_e;
    Nm_full = size(Hfull,1);
    Mr = diag(model.Mr(1:Nm_full));
    Cr = diag(model.Cr(1:Nm_full));
    Kr = diag(model.Kr(1:Nm_full));
    Kh = model.Kh(1:Nm_full, 1:Nm_full);

    Z = Hfull \ eye(Nm_full);
    Zh = Z - (-(w^2)*Mr + 1i*w*Cr + Kr + Kh);
    Mh = -real(Zh) / w^2;
    Ch = imag(Zh) / w;

    me = model.model_error;
    Zp = -(w^2) * (Mr + me.added_mass_scale * Mh) ...
         + 1i*w * (Cr + me.damping_scale * Ch) ...
         + me.flex_stiffness_scale * Kr + Kh;

    switch char(model.truncation)
        case 'reduced_Z'
            Hsub = Zp(idx_modes, idx_modes) \ eye(numel(idx_modes));
        case 'submatrix_of_full_H'
            Hp = Zp \ eye(Nm_full);
            Hsub = Hp(idx_modes, idx_modes);
        otherwise
            error('Unknown inverse truncation: %s', model.truncation);
    end
end

function sv = local_singular_values(Acell)
    % REVISION: singular values of each (whitened, half-vectorised) A_k,
    % for the conditioning/identifiability figure. sv is [min(m,n) x K].
    K = numel(Acell);
    r = min(size(Acell{1}));
    sv = nan(r, K);
    for k = 1:K
        s = svd(Acell{k});
        sv(1:numel(s), k) = s;
    end
end

function d = local_grid_spacing(x)
    x = double(x(:));
    n = numel(x);

    if n == 1
        d = 1;
        return;
    end

    if any(diff(x) <= 0)
        error('Grid must be strictly increasing.');
    end

    edges = zeros(n+1,1);
    edges(2:n) = 0.5 * (x(1:end-1) + x(2:end));
    edges(1) = x(1) - 0.5 * (x(2) - x(1));
    edges(end) = x(end) + 0.5 * (x(end) - x(end-1));

    d = diff(edges);
end

function Strue = local_extract_truth_on_inverse_grid( ...
    truth_case, truth_parent, omega_inverse, beta_inverse)
    % Extract the synthetic directional wave spectrum used by Pipeline 2.
    %
    % Preferred current field:
    %   S_eta_beta [Nomega x Nbeta]
    %
    % Legacy fallback:
    %   sdir_true  [Nomega x Nbeta]
    %
    % REVISION 6: Welch data carry the truth on their measurement lines in
    % encounter frequency (band-averaged E(omega_e, beta)); use that.
    if isfield(truth_parent, 'line_omega')
        src = struct('omega_abs', double(truth_parent.line_omega(:)), ...
            'beta_deg', double(truth_parent.beta_deg(:)), ...
            'S_eta', double(truth_parent.E_eta_lines(:)), ...
            'S_eta_beta', double(truth_parent.E_eta_beta_lines));
        truth_case = src;
        truth_parent = src;
    end

    source = truth_case;

    % Unidirectional convention:
    % When the inverse grid contains one direction, Acal uses DeltaBeta = 1
    % and the unknown is the one-dimensional spectrum S_eta(omega), not the
    % directional density S_eta_beta = S_eta/DeltaBeta_forward. Using
    % S_eta_beta here inflates the truth by approximately 1/DeltaBeta_forward
    % and corrupts Hs, relative errors, and oracle parameter selection.
    if numel(beta_inverse) == 1
        if isfield(truth_case, 'S_eta')
            Sone = double(truth_case.S_eta(:));
        elseif isfield(truth_parent, 'S_eta')
            Sone = double(truth_parent.S_eta(:));
        else
            Sone = [];
        end

        if ~isempty(Sone)
            if isfield(truth_case, 'omega_abs')
                omega_src = double(truth_case.omega_abs(:));
            elseif isfield(truth_parent, 'omega_abs')
                omega_src = double(truth_parent.omega_abs(:));
            else
                error('Cannot map unidirectional truth: omega_abs is missing.');
            end

            if numel(Sone) ~= numel(omega_src)
                error('S_eta length does not match truth omega_abs.');
            end

            if numel(omega_src) == numel(omega_inverse) && ...
                    max(abs(omega_src(:) - omega_inverse(:))) <= 1e-10
                Strue = Sone;
            else
                Strue = interp1(omega_src, Sone, omega_inverse, 'linear', 0);
            end

            Strue = max(double(Strue(:)), 0);
            return;
        end
    end

    if isfield(source, 'S_eta_beta')
        spectrum_field = 'S_eta_beta';
    elseif isfield(truth_parent, 'S_eta_beta')
        source = truth_parent;
        spectrum_field = 'S_eta_beta';
    elseif isfield(source, 'sdir_true')
        spectrum_field = 'sdir_true';
    elseif isfield(truth_parent, 'sdir_true')
        source = truth_parent;
        spectrum_field = 'sdir_true';
    else
        error(['Synthetic directional truth is missing. Expected ' ...
               'truth_case.S_eta_beta, truth.S_eta_beta, or legacy sdir_true.']);
    end

    Ssrc = double(source.(spectrum_field));

    if isfield(source, 'omega_abs')
        omega_src = double(source.omega_abs(:));
    elseif isfield(truth_parent, 'omega_abs')
        omega_src = double(truth_parent.omega_abs(:));
    else
        error('Cannot map directional truth: omega_abs is missing.');
    end

    if isfield(source, 'beta_deg')
        beta_src = double(source.beta_deg(:));
    elseif isfield(truth_parent, 'beta_deg')
        beta_src = double(truth_parent.beta_deg(:));
    else
        error('Cannot map directional truth: beta_deg is missing.');
    end

    if size(Ssrc,1) ~= numel(omega_src) && ...
            size(Ssrc,2) == numel(omega_src)
        Ssrc = Ssrc.';
    end

    if size(Ssrc,1) ~= numel(omega_src) || ...
            size(Ssrc,2) ~= numel(beta_src)
        error(['Directional truth dimensions do not match the stored ' ...
               'omega_abs and beta_deg grids.']);
    end

    % Directional interpolation first, then frequency interpolation.
    % For unidirectional cases, exact beta-grid selection is preferred so the
    % single nonzero directional bin is not artificially smeared.
    beta_indices = zeros(numel(beta_inverse),1);
    exact_beta_match = true;

    for j = 1:numel(beta_inverse)
        [distance, idx] = min(abs(beta_src - beta_inverse(j)));
        if distance > 1e-8
            exact_beta_match = false;
            break;
        end
        beta_indices(j) = idx;
    end

    if exact_beta_match && numel(beta_src) == numel(beta_inverse)
        Sbeta = Ssrc(:, beta_indices);
    else
        % REVISION 4: the truth on a coarser inverse grid is the CELL
        % AVERAGE of the fine directional density over each inverse cell
        % (cell edges midway between inverse headings). That is the
        % quantity a piecewise-constant inverse model can represent; a
        % point sample at the cell centre is not, and differs strongly for
        % wide cells (e.g. 90 deg) and peaked spreading.
        Sbeta = local_cell_average_beta(Ssrc, beta_src, beta_inverse);
    end

    if numel(omega_src) == numel(omega_inverse) && ...
            max(abs(omega_src(:) - omega_inverse(:))) <= 1e-10
        Strue = Sbeta;
    else
        Strue = interp1(omega_src, Sbeta, omega_inverse, 'linear', 0);
    end

    Strue = max(double(Strue), 0);
end

function Sbeta = local_cell_average_beta(Ssrc, beta_src, beta_inv)
    % Ssrc [Nw x Nb_src] density on beta_src; returns [Nw x Nb_inv] averages.
    beta_src = beta_src(:); beta_inv = beta_inv(:);
    nb = numel(beta_inv);
    if nb == 1
        edges = [min(beta_src); max(beta_src)];
    else
        mid = (beta_inv(1:end-1) + beta_inv(2:end)) / 2;
        edges = [beta_inv(1) - (mid(1) - beta_inv(1)); mid; ...
                 beta_inv(end) + (beta_inv(end) - mid(end))];
    end
    % Fine-grid quadrature weights (trapezoid cells around each fine heading).
    bmid = (beta_src(1:end-1) + beta_src(2:end)) / 2;
    lo = [beta_src(1); bmid];
    hi = [bmid; beta_src(end)];
    Sbeta = zeros(size(Ssrc, 1), nb);
    for j = 1:nb
        % Overlap of each fine cell [lo, hi] with the inverse cell.
        w = max(0, min(hi, edges(j+1)) - max(lo, edges(j)));
        if sum(w) <= 0
            [~, i0] = min(abs(beta_src - beta_inv(j)));
            Sbeta(:, j) = Ssrc(:, i0);
        else
            Sbeta(:, j) = Ssrc * w / sum(w);
        end
    end
end

function metrics = local_compute_case_metrics(result, Strue)
    metrics = struct();

    metrics.condition_median = ...
        result.inverse.system_info.median_condition;
    metrics.rank_mean = result.inverse.system_info.mean_rank;

    solver_fields = fieldnames(result.solvers);

    for i = 1:numel(solver_fields)
        name = solver_fields{i};
        Sout = result.solvers.(name);

        Shat = local_get_preferred_estimate(Sout);
        if isempty(Shat)
            continue;
        end

        m = struct();
        m.relative_spectrum_error = ...
            norm(Shat - Strue, 'fro') / max(norm(Strue, 'fro'), eps);

        % REVISION: negativity of the raw (unconstrained) estimate, and the
        % error after the common projection max(S,0).
        Spos = max(Shat, 0);
        m.relative_spectrum_error_projected = ...
            norm(Spos - Strue, 'fro') / max(norm(Strue, 'fro'), eps);
        m.negative_bin_fraction = mean(Shat(:) < 0);
        m.negative_energy_ratio = sum(abs(min(Shat(:), 0))) / ...
            max(sum(abs(Shat(:))), eps);
        m.most_negative_rel = min(Shat(:)) / max(max(Strue(:)), eps);

        [m.Hs_true, m.omega_peak_true] = ...
            local_spectral_characteristics( ...
                Strue, result.inverse.omega_abs, ...
                result.inverse.beta_rad);

        [m.Hs_est, m.omega_peak_est] = ...
            local_spectral_characteristics( ...
                Shat, result.inverse.omega_abs, ...
                result.inverse.beta_rad);

        m.relative_Hs_error = ...
            abs(m.Hs_est - m.Hs_true) / max(abs(m.Hs_true), eps);
        m.omega_peak_error = ...
            m.omega_peak_est - m.omega_peak_true;

        % REVISION 7: the same in the absolute frequency domain.
        if isfield(result, 'absolute')
            A = result.absolute;
            Sa = map_encounter_to_absolute(Shat, A.lines, A.a, A.omega);
            m.relative_spectrum_error_abs = ...
                norm(Sa - A.Strue, 'fro') / max(norm(A.Strue, 'fro'), eps);
            [m.Hs_true_abs, m.omega_peak_true_abs] = ...
                local_spectral_characteristics(A.Strue, A.omega, A.beta_rad);
            [m.Hs_est_abs, m.omega_peak_est_abs] = ...
                local_spectral_characteristics(Sa, A.omega, A.beta_rad);
            m.relative_Hs_error_abs = abs(m.Hs_est_abs - m.Hs_true_abs) / ...
                max(abs(m.Hs_true_abs), eps);
            m.omega_peak_error_abs = m.omega_peak_est_abs - m.omega_peak_true_abs;
        end

        metrics.(name) = m;
    end
end

function Shat = local_get_preferred_estimate(Sout)
    Shat = [];

    if isfield(Sout, 'discrepancy') && isfield(Sout.discrepancy, 'shat')
        Shat = Sout.discrepancy.shat;
    elseif isfield(Sout, 'gcv') && isfield(Sout.gcv, 'shat')
        Shat = Sout.gcv.shat;
    elseif isfield(Sout, 'ml') && isfield(Sout.ml, 'shat')
        Shat = Sout.ml.shat;
    elseif isfield(Sout, 'shat')
        Shat = Sout.shat;
    elseif isfield(Sout, 'oracle') && isfield(Sout.oracle, 'shat')
        Shat = Sout.oracle.shat;
    end
end

function [Hs, omega_peak] = ...
    local_spectral_characteristics(Sdir, omega, beta)

    if numel(beta) == 1
        % One-direction inverse output is already the 1-D spectrum S_eta.
        S1d = Sdir(:,1);
    else
        S1d = sum(Sdir .* local_grid_spacing(beta).', 2);
    end

    m0 = sum(S1d .* local_grid_spacing(omega));
    Hs = 4 * sqrt(max(m0, 0));

    [~, idx] = max(S1d);
    omega_peak = omega(idx);
end

function info = local_selection_info(name, Sout, cfg)
    % Everything needed to judge hyperparameter selection for one solver,
    % on a common lambda axis (SBE: lambda = 1/q).
    info = struct('name', string(name), 'has_grid', false, ...
        'lambda', [], 'err', [], 'crit', [], 'crit_name', "", ...
        'i_sel', NaN, 'i_oracle', NaN, 'i_lc', NaN, ...
        'shat_sel', [], 'shat_oracle', [], 'err_sel', NaN, 'err_oracle', NaN);
    switch string(name)
        case "ls"
            info.shat_sel = Sout.shat; info.shat_oracle = Sout.shat;
            info.err_sel = Sout.relerr; info.err_oracle = Sout.relerr;
            if numel(info.err_sel) > 1   % stored per frequency in some versions
                info.err_sel = NaN; info.err_oracle = NaN;
            end
            return;
        case {"tik0", "tik1", "tik2"}
            info.lambda = double(cfg.(char("lambda_" + string(name)))(:));
            info.err = Sout.relerr_grid(:);
            info.crit = Sout.gcv_grid(:);
            info.crit_name = "GCV";
            [~, info.i_sel] = min(info.crit);
            if isfield(Sout, 'lcurve')
                info.i_lc = find(info.lambda == Sout.lcurve.lambda, 1);
            end
        case {"sbe_rw", "sbe_ar2"}
            info.lambda = 1 ./ double(Sout.q_grid(:));
            info.err = Sout.relerr(:);
            info.crit = -Sout.loglik_profiled(:);   % lower = better, like GCV
            info.crit_name = "-profiled log-lik";
            [~, info.i_sel] = min(info.crit);
        otherwise
            return;
    end
    info.has_grid = true;
    [~, info.i_oracle] = min(info.err);
    info.err_sel = info.err(info.i_sel);
    info.err_oracle = info.err(info.i_oracle);
    if isfield(Sout, 'shat_all'), allS = Sout.shat_all; else, allS = Sout.shat_allq; end
    info.shat_sel = allS(:,:,info.i_sel);
    info.shat_oracle = allS(:,:,info.i_oracle);
end

function sel = local_discrepancy_selection(result, Acell, bcell, Syy, Ryy, case_cfg, cfg)
    % Discrepancy principle (Morozov): the largest lambda whose residual
    % sum_k ||A_k s_k - b_k||^2 is not above the expected data error delta^2.
    %   observation model "none":  delta^2 = sum_k E||S_hat_k - S_k||_F^2
    %                              = sum_k (tr S_k)^2 / N_r  (complex Wishart)
    %   observation model "comet": the data are whitened to unit variance per
    %                              row, so delta^2 = number of data rows.
    K = numel(Acell);
    if isfield(case_cfg.input, 'n_averages_effective')
        Nr = double(case_cfg.input.n_averages_effective);   % Welch: overlap-corrected
    elseif isfield(case_cfg.input, 'n_averages')
        Nr = double(case_cfg.input.n_averages);
    else
        Nr = double(cfg.observation.n_averages);
    end
    delta2 = 0;
    if strcmp(char(cfg.observation.model), 'comet')
        for k = 1:K
            delta2 = delta2 + numel(bcell{k});
        end
    else
        for k = 1:K
            Sk = Syy(:,:,k);
            d = norm(Sk - Ryy(:,:,k), 'fro');
            c2 = 1;                              % b_k may be scaled: convert
            if d > 0, c2 = norm(bcell{k})^2 / d^2; end
            delta2 = delta2 + c2 * real(trace(Sk))^2 / Nr;
        end
    end
    sel = struct('delta2', delta2, 'n_averages', Nr);

    names = string(fieldnames(result.solvers));
    for i = 1:numel(names)
        info = local_selection_info(names(i), result.solvers.(names(i)), cfg);
        if ~info.has_grid, continue; end
        Sout = result.solvers.(names(i));
        if isfield(Sout, 'shat_all'), allS = Sout.shat_all; else, allS = Sout.shat_allq; end
        n = size(allS, 3);
        res2 = zeros(n,1);
        for j = 1:n
            X = allS(:,:,j);
            for k = 1:K
                res2(j) = res2(j) + norm(Acell{k} * X(k,:).' - bcell{k})^2;
            end
        end
        sel.(char(names(i))) = local_pick_discrepancy(res2, delta2, info);
    end

    % REVISION 9: fallback when the target is not reachable (even the
    % smallest lambda leaves more misfit than the sampling error: model
    % error dominates, e.g. 2 modes or a coarse direction grid). The rule
    % then uses GCV instead of the smallest lambda. SBE-RW/AR2 take the GCV
    % lambda of their Tikhonov twin (Tik-1/Tik-2, same grid), so the
    % equivalence holds for the selected estimate too; without the twin
    % they use their own profiled likelihood.
    twin = struct('tik0', "tik0", 'tik1', "tik1", 'tik2', "tik2", ...
                  'sbe_rw', "tik1", 'sbe_ar2', "tik2");
    for i = 1:numel(names)
        nm = char(names(i));
        if ~isfield(sel, nm) || sel.(nm).reached, continue; end
        info = local_selection_info(names(i), result.solvers.(nm), cfg);
        j_fb = info.i_sel;                 % own GCV / likelihood
        fb_name = info.crit_name;
        if isfield(twin, nm) && isfield(result.solvers, char(twin.(nm)))
            it = local_selection_info(twin.(nm), result.solvers.(char(twin.(nm))), cfg);
            [~, j_fb] = min(abs(log(info.lambda) - log(it.lambda(it.i_sel))));
            fb_name = "GCV";
        end
        d = sel.(nm);
        d.i_sel_unreached = d.i_sel;
        d.i_sel = j_fb;
        d.lambda = info.lambda(j_fb);
        d.err = info.err(j_fb);
        d.fallback = fb_name;
        sel.(nm) = d;
    end
end

function d = local_pick_discrepancy(res2, target, info)
    ok = find(res2 <= target);
    if ~isempty(ok)
        [~, m] = max(info.lambda(ok)); j_sel = ok(m);
    else
        [~, j_sel] = min(abs(log(res2 ./ target)));
    end
    d = struct('res2', res2, 'i_sel', j_sel, 'lambda', info.lambda(j_sel), ...
        'err', info.err(j_sel), 'reached', ~isempty(ok), 'fallback', "");
end

function solvers = local_attach_discrepancy(result, cfg, Acell, bcell, ...
    Strue, case_cfg, solver_opts, beta_rad)
    solvers = result.solvers;
    D = result.selection_discrepancy;
    names = string(fieldnames(solvers));
    for i = 1:numel(names)
        nm = char(names(i));
        if ~isfield(D, nm), continue; end
        d = D.(nm);
        Sout = solvers.(nm);
        info = local_selection_info(names(i), Sout, cfg);
        if isfield(Sout, 'shat_all'), allS = Sout.shat_all; else, allS = Sout.shat_allq; end
        disc = struct();
        disc.lambda = d.lambda;
        disc.shat = allS(:,:,d.i_sel);
        disc.relerr = info.err(d.i_sel);
        disc.on_grid_edge = any(d.i_sel == [1 numel(info.err)]);
        disc.reached = d.reached;
        disc.exact = false;
        if isfield(d, 'exact') && ~isempty(d.exact)
            % REVISION 18: exact crossing (bisection) instead of the grid point
            disc.lambda = d.exact.lambda;
            disc.shat = d.exact.shat;
            disc.relerr = d.exact.err;
            disc.exact = true;
        end
        if any(names(i) == ["sbe_rw", "sbe_ar2"])
            disc.q = 1 / disc.lambda;
            disc.uncertainty = local_sbe_uncertainty(names(i), disc.q, Acell, ...
                bcell, Strue, case_cfg, solver_opts, cfg, beta_rad);
        end
        solvers.(nm).discrepancy = disc;
    end
end

function U = local_sbe_uncertainty(name, q, Acell, bcell, Strue, case_cfg, ...
    solver_opts, cfg, beta_rad)
    % Posterior uncertainty from the RTS smoother at the selected q.
    % The filter runs with Sigma_k = I, so the posterior covariance is
    % sigma^2 * P_smooth, with sigma^2 = sum(innovation^2 / S_k) / M, the
    % noise scale the filter itself infers from the data (profiled).
    switch char(name)
        case 'sbe_rw'
            setup = prepare_sbe_rw_setup(Acell, bcell, Strue, ...
                case_cfg.solver.sbe_rw_a, solver_opts);
            [~, x, ~, ll_parts, P] = run_sbe_directional_rw_precomputed( ...
                setup, q, cfg.use_nonnegative_clipping);
        case 'sbe_ar2'
            setup = prepare_sbe_ar2_setup(Acell, bcell, Strue, ...
                case_cfg.solver.sbe_ar2_a1, case_cfg.solver.sbe_ar2_a2, solver_opts);
            [x, ~, ll_parts, P] = run_sbe_directional_ar2_precomputed( ...
                setup, q, cfg.use_nonnegative_clipping);
    end
    [~, sigma2] = profiled_loglik(ll_parts);
    [K, Nb] = size(x);
    if numel(beta_rad) == 1
        w = 1;
    else
        w = local_grid_spacing(beta_rad(:));
    end
    sd = zeros(K, Nb);
    sd_int = zeros(K, 1);
    for k = 1:K
        Pk = sigma2 * real(P(:,:,k));
        sd(k,:) = sqrt(max(diag(Pk), 0)).';
        sd_int(k) = sqrt(max(w(:).' * Pk * w(:), 0));
    end
    S1_true = local_integrate_beta(Strue, beta_rad);
    S1_hat = local_integrate_beta(x, beta_rad);
    in_band = abs(S1_hat - S1_true) <= 2 * sd_int;
    sig = S1_true > 0.01 * max(S1_true);          % lines that carry energy
    U = struct();
    U.sigma2 = sigma2;
    U.sd = sd;                                    % K x Nb, per (omega, beta)
    U.sd_integrated = sd_int;                     % K x 1, of the 1-D spectrum
    U.coverage_2sd = mean(in_band(sig));          % ~0.95 if well calibrated
    U.coverage_2sd_all = mean(in_band);
    U.note = ['Posterior sd from the RTS smoother at the discrepancy q, ' ...
              'scaled by the profiled noise variance. Coverage = fraction of ' ...
              'energetic lines where |error| <= 2 sd (0.95 if calibrated).'];
end

function sel = local_exact_discrepancy(sel, result, Acell, bcell, Strue, ...
    case_cfg, cfg, solver_opts)
    % REVISION 18: the grid has ~1.2 decades between points, so the grid
    % choice (largest lambda with misfit <= delta^2) can be up to a factor
    % ~15 below the crossing. Bisection in log(lambda) between the chosen
    % grid point (misfit <= delta^2) and the next larger lambda (misfit >
    % delta^2) finds the crossing; the estimate is taken on the feasible
    % side. Not done when the target is not reached (fallback) or when the
    % choice is the largest lambda of the grid. Adds n_bisect solves.
    nb = 10;
    if isfield(cfg.selection, 'n_bisect'), nb = cfg.selection.n_bisect; end
    clip = cfg.use_nonnegative_clipping;
    K = numel(Acell);
    names = fieldnames(result.solvers);
    for i = 1:numel(names)
        nm = names{i};
        if ~isfield(sel, nm), continue; end
        d = sel.(nm);
        d.lambda_grid = d.lambda;
        d.exact = [];
        if ~d.reached, sel.(nm) = d; continue; end
        info = local_selection_info(nm, result.solvers.(nm), cfg);
        lam = info.lambda(:);
        larger = find(lam > lam(d.i_sel));
        if isempty(larger), sel.(nm) = d; continue; end
        [~, m] = min(lam(larger)); jn = larger(m);
        solve = local_single_solver(nm, Acell, bcell, Strue, case_cfg, solver_opts, clip);
        Sout = result.solvers.(nm);
        if isfield(Sout, 'shat_all'), allS = Sout.shat_all; else, allS = Sout.shat_allq; end
        lo = log(lam(d.i_sel)); hi = log(lam(jn));
        S_lo = allS(:,:,d.i_sel); r_lo = d.res2(d.i_sel);
        for it = 1:nb
            mid = 0.5 * (lo + hi);
            S = solve(exp(mid));
            r = 0;
            for k = 1:K, r = r + norm(Acell{k} * S(k,:).' - bcell{k})^2; end
            if r <= sel.delta2
                lo = mid; S_lo = S; r_lo = r;
            else
                hi = mid;
            end
        end
        d.exact = struct('lambda', exp(lo), 'shat', S_lo, 'res2', r_lo, ...
            'err', norm(S_lo - Strue, 'fro') / max(norm(Strue, 'fro'), eps), ...
            'bracket_decades', (hi - lo) / log(10));
        d.lambda = exp(lo);
        d.err = d.exact.err;
        sel.(nm) = d;
    end
end

function solve = local_single_solver(nm, Acell, bcell, Strue, case_cfg, opts, clip)
    % One solve at a given lambda (SBE: q = 1/lambda), same set-up as the sweep.
    switch nm
        case 'tik0'
            solve = @(lam) local_first_page( ...
                solve_tik0_vector_per_freq(Acell, bcell, Strue, lam, clip, opts));
        case {'tik1', 'tik2'}
            order = 1; if strcmp(nm, 'tik2'), order = 2; end
            st = prepare_tik_batch_setup(Acell, bcell, order, opts);
            solve = @(lam) solve_tik_batch_from_setup(st, lam, clip, false);
        case 'sbe_rw'
            st = prepare_sbe_rw_setup(Acell, bcell, Strue, case_cfg.solver.sbe_rw_a, opts);
            solve = @(lam) local_sbe_rw_x(st, 1 / lam, clip);
        case 'sbe_ar2'
            st = prepare_sbe_ar2_setup(Acell, bcell, Strue, case_cfg.solver.sbe_ar2_a1, ...
                case_cfg.solver.sbe_ar2_a2, opts);
            solve = @(lam) run_sbe_directional_ar2_precomputed(st, 1 / lam, clip);
        otherwise
            error('No single solve for %s.', nm);
    end
end

function S = local_first_page(T)
    S = T.shat_all(:,:,1);
end

function x = local_sbe_rw_x(setup, q, clip)
    [~, x] = run_sbe_directional_rw_precomputed(setup, q, clip);
end

function [E, NS] = local_noise_study(result, Acell, bcell, Strue, case_cfg, cfg, ...
    solver_opts, beta_rad, solver_name)
    % REVISION 18 (replaces the diagnostic Scripts 09-16). SBE AR(1).
    % Two noise models for the data error eps_k of line k:
    %   equal     Cov(eps_k) = sigma^2 I
    %   sampling  Cov(eps_k) = sigma^2 v_k I, v_k = (tr S_yy,k)^2 / (N n_k):
    %             the sampling (complex Wishart) error of the averaged
    %             cross-spectra, per data entry, in the units of b_k
    % Two rules for q, each with each noise model:
    %   disc      discrepancy principle, exact (bisection): the smallest q
    %             with misfit <= expected error; equal: sum_k r_k <= delta^2,
    %             sampling: sum_k r_k / v_k <= sum_k n_k
    %   ml        profiled marginal likelihood, refined by golden section
    % Reference: best q per noise model (smallest error, refined).
    % Adaptive q_k (one per line, scaling the frequency AND heading smoothing):
    %   adapt_cm  covariance matching, equal weights, from the disc q
    %   adapt_ml  local likelihood (9 lines), sampling weights, from the ml q
    % Bounds: posterior sd of the 1-D spectrum (filter, sigma^2 profiled) and
    % coverage on lines with energy; Monte Carlo propagation of the sampling
    % error for disc_equal, disc_sampling and ml_sampling.
    % Errors: absolute domain after max(S, 0), as Script 04.
    % solver_name: 'sbe_rw' (all of the above) or 'sbe_ar2' (no adaptive q_k).
    o = cfg.noise_study;
    clip = cfg.use_nonnegative_clipping;
    Aabs = result.absolute;
    St_abs = double(Aabs.Strue); nt = max(norm(St_abs, 'fro'), eps);

    % REVISION 19: estimation band (see Script 01, cfg.noise_study.band_c).
    % All estimates below are computed on the lines kb = k1:k2 and padded
    % with zeros to the full grid before errors are computed.
    Kfull = numel(bcell); Nb = size(Strue, 2);
    [k1, k2, band_ratio] = local_estimation_band(result, Kfull, o);
    kb = (k1:k2).';
    pad = @(Ssub) [zeros(k1 - 1, Nb); Ssub; zeros(Kfull - k2, Nb)];
    ferr = @(S) norm(map_encounter_to_absolute(max(real(pad(S)), 0), Aabs.lines, Aabs.a, ...
        Aabs.omega) - St_abs, 'fro') / nt;
    v_full = local_sampling_noise(result, bcell, cfg);
    Acell = Acell(kb); bcell = bcell(kb); Strue = Strue(kb, :);

    if nargin < 9, solver_name = 'sbe_rw'; end
    is_rw = strcmp(solver_name, 'sbe_rw');
    if is_rw
        su = prepare_sbe_rw_setup(Acell, bcell, Strue, case_cfg.solver.sbe_rw_a, solver_opts);
        su.sbe_order = 1; twin = 'tik1'; qg = double(cfg.q_grid_rw(:));
    else
        su = prepare_sbe_ar2_setup(Acell, bcell, Strue, case_cfg.solver.sbe_ar2_a1, ...
            case_cfg.solver.sbe_ar2_a2, solver_opts);
        su.sbe_order = 2; twin = 'tik2'; qg = double(cfg.q_grid_ar2(:));
    end
    K = su.K; nk = cellfun(@numel, bcell(:));
    v = v_full(kb);
    ss = su;
    for k = 1:K, ss.Rk_cell{k} = (v(k) / mean(v)) * eye(nk(k)); end
    setups = struct('equal', su, 'sampling', ss);
    % equal weights: total expected sampling error of the lines in the band
    target = struct('equal', sum(v .* nk), 'sampling', sum(nk));
    wb = local_grid_spacing(beta_rad(:)); if numel(beta_rad) == 1, wb = 1; end
    S1t = local_integrate_beta(Strue, beta_rad);
    sig = S1t > 0.01 * max(S1t);

    % fallback q when the discrepancy target is not reached: as Script 03,
    % the GCV choice of the Tikhonov twin (Tik-1), else the likelihood q
    q_fb = NaN;
    if isfield(result.solvers, twin)
        it = local_selection_info(twin, result.solvers.(twin), cfg);
        q_fb = 1 / it.lambda(it.i_sel);
    end

    n_bisect = 10;
    if isfield(cfg, 'selection') && isfield(cfg.selection, 'n_bisect')
        n_bisect = cfg.selection.n_bisect;
    end
    nq = numel(qg);
    NS = struct('v', v_full, 'n_entries', nk, 'q_grid', qg, 'target', target, ...
        'band', [k1 k2], 'band_c', o.band_c, 'band_ratio', band_ratio);
    E = struct();
    models = {'equal', 'sampling'};
    for im = 1:2
        m = models{im}; mm = m; st = setups.(mm);
        misfit = @(S) local_weighted_misfit(S, Acell, bcell, v, m);
        g = struct('err', nan(nq, 1), 'll', nan(nq, 1), 'misfit', nan(nq, 1));
        for j = 1:nq
            [S, parts] = local_sbe_run(st, qg(j), clip);
            g.err(j) = ferr(S); g.ll(j) = profiled_loglik(parts); g.misfit(j) = misfit(S);
        end
        g.ll(~isfinite(g.ll)) = -Inf;
        NS.grid.(mm) = g;

        % discrepancy, exact: smallest q with misfit <= target
        j = find(g.misfit <= target.(mm), 1, 'first');
        reached = ~isempty(j); edge = false;
        if reached && j > 1
            lo = log(qg(j - 1)); hi = log(qg(j));        % lo infeasible, hi feasible
            for it = 1:n_bisect
                mid = 0.5 * (lo + hi);
                S = local_sbe_run(st, exp(mid), clip);
                if misfit(S) <= target.(mm), hi = mid; else, lo = mid; end
            end
            q_disc = exp(hi);
        elseif reached
            q_disc = qg(1); edge = true;
        else
            q_disc = q_fb;
            if ~isfinite(q_disc), [~, jm] = max(g.ll); q_disc = qg(jm); end
        end
        E.(['disc_' mm]) = local_ns_estimate(st, q_disc, ferr, wb, S1t, sig, clip);
        E.(['disc_' mm]).reached = reached;
        E.(['disc_' mm]).weighting_name = m;
        E.(['disc_' mm]).on_grid_edge = edge;

        % likelihood, refined
        [~, jm] = max(g.ll);
        q_ml = local_golden(@(lq) -local_ll(st, exp(lq), clip), qg, jm, -g.ll(jm), o.n_golden);
        E.(['ml_' mm]) = local_ns_estimate(st, q_ml, ferr, wb, S1t, sig, clip);
        E.(['ml_' mm]).on_grid_edge = any(jm == [1 nq]);
        E.(['ml_' mm]).weighting_name = m;

        % best q (oracle), refined
        [~, jb] = min(g.err);
        q_b = local_golden(@(lq) ferr(local_sbe_run(st, exp(lq), clip)), qg, jb, g.err(jb), o.n_golden);
        E.(['best_' mm]) = local_ns_estimate(st, q_b, ferr, wb, S1t, sig, clip);
        E.(['best_' mm]).on_grid_edge = any(jb == [1 nq]);
        E.(['best_' mm]).weighting_name = m;
    end
    for nm = {'ml_equal', 'ml_sampling', 'best_equal', 'best_sampling'}
        E.(nm{1}).reached = true;
    end

    % Monte Carlo propagation of the sampling error (the estimator is linear
    % in the data, so the spread follows from the noise alone)
    if o.n_mc > 0
        rs = rng; rng(1);
        real_b = isreal(bcell{1});
        for nm = {'disc_equal', 'disc_sampling', 'ml_sampling'}
            e = E.(nm{1}); st = setups.(e.weighting_name);
            sn = st; S1mc = zeros(K, o.n_mc);
            for i = 1:o.n_mc
                for k = 1:K
                    if real_b
                        sn.bcell{k} = sqrt(v(k)) * randn(nk(k), 1);
                    else
                        sn.bcell{k} = sqrt(v(k) / 2) * (randn(nk(k), 1) + 1i * randn(nk(k), 1));
                    end
                end
                Sn = local_sbe_run(sn, e.q, clip);
                S1mc(:, i) = local_integrate_beta(real(Sn), beta_rad);
            end
            e.sd_mc = std(S1mc, 0, 2);
            e.coverage_mc = mean(abs(e.S1(sig) - S1t(sig)) <= 2 * e.sd_mc(sig));
            E.(nm{1}) = e;
        end
        rng(rs);
    end

    % adaptive q_k (AR(1) only: the adaptive filters exist for AR(1))
    if is_rw
    q0 = E.disc_equal.q;
    [~, ~, ~, parts] = run_sbe_directional_rw_precomputed(su, q0, clip);
    [~, s2] = profiled_loglik(parts);
    if isfield(o, 'cm_sigma2') && string(o.cm_sigma2) == "sampling", s2 = mean(v); end
    [Sa, ia] = run_sbe_rw_adaptive(su, q0, s2, struct('window', o.window, 'lo', o.cm_lo, ...
        'hi', o.cm_hi, 'relax_only', false, 'tie_head', true));
    Ecm = local_ns_wrap(Sa, q0, ia.q, ferr, beta_rad, 'equal', 'covariance matching');
    if isfield(o, 'cm_per_line') && o.cm_per_line
        % REVISION 21 (the paper method): the expected sampling error of
        % EACH line in the matching (noise_var = v_k), equal weights in the
        % estimate itself. The version with the profiled sigma^2 is kept as
        % adapt_cm_prof (same as script_inverse_problem_03b).
        E.adapt_cm_prof = Ecm;
        th = true; if isfield(o, 'cm_tie_head'), th = logical(o.cm_tie_head); end
        [Sa, ia] = run_sbe_rw_adaptive(su, q0, mean(v), struct('window', o.window, 'lo', o.cm_lo, ...
            'hi', o.cmv_hi, 'relax_only', false, 'tie_head', th, 'noise_var', v(:)));
        E.adapt_cm = local_ns_wrap(Sa, q0, ia.q, ferr, beta_rad, 'equal', ...
            'covariance matching, sampling error per line');
        E.adapt_cm.tie_head = th;
    else
        E.adapt_cm = Ecm;
    end
    q0 = E.ml_sampling.q;
    [~, ~, ~, parts] = run_sbe_directional_rw_precomputed(ss, q0, clip);
    [~, s2] = profiled_loglik(parts);
    [Sa, ia] = sbe_rw_local_ml(ss, q0, s2, struct('grid_rel', o.ml_grid_rel, 'window', o.window));
    E.adapt_ml = local_ns_wrap(Sa, q0, ia.q, ferr, beta_rad, 'sampling', 'likelihood');
    end

    % REVISION 19: back to the full grid (zero outside the band)
    fn = fieldnames(E);
    for i = 1:numel(fn)
        e = E.(fn{i});
        e.shat = pad(e.shat);
        e.S1 = [zeros(k1 - 1, 1); e.S1(:); zeros(Kfull - k2, 1)];
        if ~isempty(e.sd_int), e.sd_int = [nan(k1 - 1, 1); e.sd_int(:); nan(Kfull - k2, 1)]; end
        if ~isempty(e.sd_mc),  e.sd_mc  = [nan(k1 - 1, 1); e.sd_mc(:);  nan(Kfull - k2, 1)]; end
        if ~isempty(e.q_k),    e.q_k    = [nan(k1 - 1, 1); e.q_k(:);    nan(Kfull - k2, 1)]; end
        e.band = [k1 k2];
        E.(fn{i}) = e;
    end

    % labels
    lab = struct('disc', 'discrepancy', 'ml', 'likelihood', 'best', 'best q');
    fn = fieldnames(E);
    for i = 1:numel(fn)
        nm = fn{i};
        [p1, rest] = strtok(nm, '_');
        if isfield(lab, p1)
            E.(nm).weighting = rest(2:end);
            E.(nm).rule = lab.(p1);
        end
        if isfield(E.(nm), 'weighting_name')
            E.(nm) = rmfield(E.(nm), 'weighting_name');
        end
    end
    NS.note = ['Noise model x rule study, SBE AR(1). Estimates in ' ...
        'result.solvers.sbe_rw.noise_study; errors absolute domain after max(S,0).'];
end

function [k1, k2, r] = local_estimation_band(result, K, o)
    % REVISION 19: the contiguous run of lines around the response peak on
    % which tr(S_yy - R) > band_c * tr(R), with the ratio smoothed over
    % band_window lines. band_c <= 0: all lines.
    k1 = 1; k2 = K; r = [];
    if ~isfield(o, 'band_c') || o.band_c <= 0, return; end
    Syy = result.input.Syy_measured; Ryy = result.input.Ryy_noise;
    if size(Syy, 3) ~= K, warning('Band: %d lines in Syy, %d systems; band off.', size(Syy, 3), K); return; end
    r = zeros(K, 1);
    for k = 1:K
        r(k) = real(trace(Syy(:,:,k) - Ryy(:,:,k))) / max(real(trace(Ryy(:,:,k))), realmin);
    end
    w = 9; if isfield(o, 'band_window'), w = o.band_window; end
    rs = movmean(r, w);
    [~, kp] = max(rs);
    k1 = kp; while k1 > 1 && rs(k1 - 1) > o.band_c, k1 = k1 - 1; end
    k2 = kp; while k2 < K && rs(k2 + 1) > o.band_c, k2 = k2 + 1; end
    fprintf('  estimation band: lines %d-%d of %d (tr(S-R) > %.3g tr R)\n', k1, k2, K, o.band_c);
end

function e = local_ns_estimate(st, q, ferr, wb, S1t, sig, clip)
    % estimate at q, its error, and its posterior bounds (sigma^2 profiled)
    [S, parts, P] = local_sbe_run(st, q, clip);
    [~, s2] = profiled_loglik(parts);
    K = size(S, 1); sd = zeros(K, 1);
    for k = 1:K, sd(k) = sqrt(max(s2 * real(wb(:).' * P(:,:,k) * wb(:)), 0)); end
    S1 = real(S) * wb(:);
    e = struct('q', q, 'q_k', [], 'shat', S, 'err', ferr(S), 'S1', S1, ...
        'sd_int', sd, 'sigma2', s2, ...
        'coverage', mean(abs(S1(sig) - S1t(sig)) <= 2 * sd(sig)), ...
        'sd_mc', [], 'coverage_mc', NaN, 'reached', true, 'on_grid_edge', false, ...
        'weighting_name', '');
end

function e = local_ns_wrap(S, q0, qk, ferr, beta_rad, weighting, rule)
    e = struct('q', median(qk), 'q_k', qk(:), 'q_start', q0, 'shat', S, 'err', ferr(S), ...
        'S1', local_integrate_beta(real(S), beta_rad), 'sd_int', [], 'sigma2', NaN, ...
        'coverage', NaN, 'sd_mc', [], 'coverage_mc', NaN, 'reached', true, ...
        'on_grid_edge', false, 'weighting', weighting, 'rule', ['adaptive ' rule]);
end

function r = local_weighted_misfit(S, Acell, bcell, v, m)
    r = 0;
    for k = 1:numel(Acell)
        rk = norm(Acell{k} * S(k,:).' - bcell{k})^2;
        if strcmp(m, 'sampling'), rk = rk / v(k); end
        r = r + rk;
    end
end

function [S, parts, P] = local_sbe_run(st, q, clip)
    % one SBE AR(1) or AR(2) run: smoothed estimate, likelihood parts, and
    % (if asked) the smoothed posterior covariance of the spectrum
    if st.sbe_order == 1
        if nargout > 2
            [~, S, ~, parts, P] = run_sbe_directional_rw_precomputed(st, q, clip);
        else
            [~, S, ~, parts] = run_sbe_directional_rw_precomputed(st, q, clip);
        end
    else
        if nargout > 2
            [S, ~, parts, P] = run_sbe_directional_ar2_precomputed(st, q, clip);
        else
            [S, ~, parts] = run_sbe_directional_ar2_precomputed(st, q, clip);
        end
    end
end

function ll = local_ll(st, q, clip)
    [~, parts] = local_sbe_run(st, q, clip);
    ll = profiled_loglik(parts);
    if ~isfinite(ll), ll = -Inf; end
end

function q = local_golden(fun, qg, j, fj, n)
    % golden-section search of fun(log q) on the two grid steps around grid
    % point j; returns the best q evaluated (the grid point if none is better)
    nq = numel(qg);
    a = log(qg(max(j - 1, 1))); b = log(qg(min(j + 1, nq)));
    best = log(qg(j)); fbest = fj;
    if b <= a, q = exp(best); return; end
    r = (sqrt(5) - 1) / 2;
    c = b - r * (b - a); d = a + r * (b - a);
    fc = fun(c); fd = fun(d);
    for it = 1:n
        if fc < fd
            b = d; d = c; fd = fc; c = b - r * (b - a); fc = fun(c);
        else
            a = c; c = d; fc = fd; d = a + r * (b - a); fd = fun(d);
        end
        if fc < fbest, best = c; fbest = fc; end
        if fd < fbest, best = d; fbest = fd; end
    end
    q = exp(best);
end

function v = local_sampling_noise(result, bcell, cfg)
    % Expected sampling-error variance per data entry of every line, in the
    % units of b: E||S_hat_k - S_k||_F^2 = (tr S_k)^2 / N (complex Wishart),
    % converted to the (possibly scaled) data vector as in the discrepancy
    % target. With whitened data ("comet") every entry has unit variance.
    K = numel(bcell); v = ones(K, 1);
    if strcmp(char(cfg.observation.model), 'comet'), return; end
    Syy = result.input.Syy_measured; Ryy = result.input.Ryy_noise;
    N = result.selection_discrepancy.n_averages;
    for k = 1:K
        d = norm(Syy(:,:,k) - Ryy(:,:,k), 'fro');
        c2 = 1; if d > 0, c2 = norm(bcell{k})^2 / d^2; end
        v(k) = c2 * real(trace(Syy(:,:,k)))^2 / N / numel(bcell{k});
    end
    v = max(v, eps * max(v));
end

function C = local_model_consistency(Acell, bcell, Strue, Syy, Ryy, Nr, cfg, solver_opts, n_rep)
    K = numel(Acell);
    if size(Strue, 1) ~= K
        error('Truth has %d lines but the inverse systems have %d.', size(Strue,1), K);
    end
    res = zeros(K,1); dlt = zeros(K,1); bn = zeros(K,1);
    bcrime = cell(K,1);
    for k = 1:K
        sk = Strue(k,:).';
        sk(~isfinite(sk)) = 0;
        bcrime{k} = Acell{k} * sk;
        res(k) = norm(bcrime{k} - bcell{k});
        bn(k) = norm(bcell{k});
        d = norm(Syy(:,:,k) - Ryy(:,:,k), 'fro');
        c2 = 1;
        if d > 0, c2 = bn(k)^2 / d^2; end
        dlt(k) = sqrt(c2 * real(trace(Syy(:,:,k)))^2 / Nr);
    end
    C = struct();
    C.res_line = res;                 % ||A_k s_true,k - b_k||
    C.delta_line = dlt;               % expected sampling error per line
    C.b_line = bn;
    C.misfit_ratio = sqrt(sum(res.^2) / max(sum(dlt.^2), realmin));
    C.relative_misfit = sqrt(sum(res.^2) / max(sum(bn.^2), realmin));
    o = solver_opts; o.n_timing_repeats = 1; o.tik_trace = "none";
    t0 = solve_tik0_vector_per_freq(Acell, bcrime, Strue, cfg.lambda_tik0, ...
        cfg.use_nonnegative_clipping, solver_opts);
    [t1, ~] = solve_tik_batch_directional_fair(Acell, bcrime, Strue, 1, ...
        cfg.lambda_tik1, NaN, cfg.use_nonnegative_clipping, 'Tik-1 (inverse crime)', o);
    [C.crime_err_tik0, i0] = min(t0.relerr_grid);
    [C.crime_err_tik1, i1] = min(t1.relerr_grid);
    C.crime_shat_tik1 = t1.shat_all(:,:,i1);
    C.crime_shat_tik0 = t0.shat_all(:,:,i0);

    % REVISION 7b: inverse crime WITH sampling error. The exact crime above
    % only proves full column rank (it is ~0 whenever A_k has rank Nb). Here
    % the data are b = h(S_hat - R), S_hat a complex-Wishart sample with
    % N = N_eff averages of S = (model response of s_true) + R. No model
    % error, realistic sampling error: the oracle error is then the
    % identifiability limit of the grid at this N, for this sea state.
    % Repeated over n_rep seeds (the spread shows whether the actual case
    % is a typical or an unlucky draw).
    if nargin < 9, n_rep = 5; end
    Ny = round(sqrt(numel(bcell{1})));
    idx_diag = sub2ind([Ny Ny], 1:Ny, 1:Ny).';
    [iu, ju] = find(triu(true(Ny), 1));
    idx_up = sub2ind([Ny Ny], iu, ju);
    nu = numel(idx_up);
    Nint = max(1, round(Nr));
    e0 = zeros(n_rep,1); e1 = zeros(n_rep,1);
    st = rng; rng(12345, 'twister');
    for r = 1:n_rep
        bn_r = cell(K,1);
        for k = 1:K
            h = bcrime{k};
            X = zeros(Ny);
            X(idx_diag) = h(1:Ny);
            X(idx_up) = (h(Ny+1:Ny+nu) + 1i*h(Ny+nu+1:end)) / sqrt(2);
            X = X + triu(X, 1)';
            d = norm(Syy(:,:,k) - Ryy(:,:,k), 'fro');
            sc = 1; if d > 0, sc = bn(k) / d; end      % b may be scaled
            Stot = X / sc + Ryy(:,:,k);
            Stot = (Stot + Stot') / 2;
            [V, D] = eig(Stot); L = V * sqrt(diag(max(real(diag(D)), 0)));
            Z = L * (randn(Ny, Nint) + 1i*randn(Ny, Nint)) / sqrt(2);
            Sh = (Z * Z') / Nint - Ryy(:,:,k);
            Sh = sc * (Sh + Sh') / 2;
            bn_r{k} = [real(Sh(idx_diag)); sqrt(2)*real(Sh(idx_up)); sqrt(2)*imag(Sh(idx_up))];
        end
        q0 = solve_tik0_vector_per_freq(Acell, bn_r, Strue, cfg.lambda_tik0, ...
            cfg.use_nonnegative_clipping, solver_opts);
        [q1, ~] = solve_tik_batch_directional_fair(Acell, bn_r, Strue, 1, ...
            cfg.lambda_tik1, NaN, cfg.use_nonnegative_clipping, 'Tik-1 (crime + sampling)', o);
        [e0(r), j0] = min(q0.relerr_grid);
        [e1(r), j1] = min(q1.relerr_grid);
        if r == 1
            C.noisy_shat_tik1 = q1.shat_all(:,:,j1);
        end
    end
    rng(st);
    if n_rep == 0
        e0 = NaN; e1 = NaN; C.noisy_shat_tik1 = C.crime_shat_tik1;
    end
    C.noisy_err_tik0 = e0; C.noisy_err_tik1 = e1;
    C.noisy_n_averages = Nint;
end

function A = local_absolute_setup(model, forward, truth_case, truth_parent, ...
    Strue, fold_info, use_lines)
    % Mapping data and the truth in the absolute domain (REVISION 7).
    A = struct();
    A.lines = double(model.omega_abs(:));
    A.beta_rad = double(model.beta_rad(:));
    Nb = numel(A.beta_rad);
    if ~use_lines
        A.omega = A.lines;
        A.a = zeros(Nb, 1);
        A.Strue = Strue;
        A.map_check = 0;
        A.identity = true;
        return;
    end
    A.identity = false;
    A.omega = double(forward.omega_abs(:));
    % encounter coefficient per (folded) inverse heading
    a_unf = model.encounter_a(:);
    if isempty(fold_info)
        A.a = a_unf;
        beta_unf = model.beta_deg(:);
    else
        beta_unf = model.beta_deg_unfolded(:);
        A.a = zeros(Nb, 1);
        for j = 1:Nb
            [~, m] = min(abs(beta_unf - model.beta_deg(j)));
            A.a(j) = a_unf(m);
        end
    end
    % absolute truth: the stored S(omega, beta) on the absolute grid, cell-
    % averaged over the inverse headings and folded like the estimate
    src = struct('omega_abs', double(truth_parent.omega_abs(:)), ...
        'beta_deg', double(truth_parent.beta_deg(:)), ...
        'S_eta', double(truth_parent.S_eta(:)), ...
        'S_eta_beta', double(truth_parent.S_eta_beta));
    St = local_extract_truth_on_inverse_grid(src, src, A.omega, beta_unf);
    if ~isempty(fold_info)
        St = fold_spectrum(St, fold_info);
    end
    A.Strue = St;
    % check: the encounter-domain truth mapped back vs the absolute truth
    Sm = map_encounter_to_absolute(Strue, A.lines, A.a, A.omega);
    A.map_check = norm(Sm - St, 'fro') / max(norm(St, 'fro'), eps);
    A.Strue_mapped_from_encounter = Sm;
end

function A = local_absolute_errors(result, cfg)
    % Errors of every estimate in the absolute domain (REVISION 7):
    %   err_grid.(solver)   error at every lambda / q of the sweep
    %   err_sel.(solver)    at the discrepancy choice (primary)
    %   err_heur.(solver)   at the GCV / likelihood choice
    %   err_oracle.(solver) best over the sweep (oracle in the absolute domain)
    A = result.absolute;
    St = A.Strue;
    nt = max(norm(St, 'fro'), eps);
    f = @(E) norm(map_encounter_to_absolute(E, A.lines, A.a, A.omega) - St, 'fro') / nt;
    names = string(fieldnames(result.solvers));
    A.err_grid = struct(); A.err_sel = struct(); A.err_heur = struct(); A.err_oracle = struct();
    for i = 1:numel(names)
        nm = char(names(i));
        info = local_selection_info(names(i), result.solvers.(nm), cfg);
        Sout = result.solvers.(nm);
        if ~info.has_grid
            if isfield(Sout, 'shat')
                e = f(Sout.shat);
                A.err_grid.(nm) = e; A.err_sel.(nm) = e;
                A.err_heur.(nm) = e; A.err_oracle.(nm) = e;
            end
            continue;
        end
        if isfield(Sout, 'shat_all'), allS = Sout.shat_all; else, allS = Sout.shat_allq; end
        n = size(allS, 3);
        e = nan(n, 1);
        for j = 1:n
            e(j) = f(allS(:,:,j));
        end
        A.err_grid.(nm) = e;
        A.err_heur.(nm) = e(info.i_sel);
        A.err_oracle.(nm) = min(e);
        A.err_sel.(nm) = A.err_heur.(nm);
        if isfield(result, 'selection_discrepancy') && ...
                isfield(result.selection_discrepancy, nm)
            A.err_sel.(nm) = e(result.selection_discrepancy.(nm).i_sel);
        end
        if isfield(Sout, 'discrepancy') && isfield(Sout.discrepancy, 'shat')
            A.err_sel.(nm) = f(Sout.discrepancy.shat);   % REVISION 18: exact choice
        end
    end
end

function E = local_equivalence(result, cfg)
    % Largest relative difference ||S_tik - S_sbe||_F / ||S_tik||_F over all
    % lambda of the sweep with a valid SBE run at q = 1/lambda.
    E = struct('tik1_sbe_rw', NaN, 'tik2_sbe_ar2', NaN, ...
        'n_tik1_sbe_rw', 0, 'n_tik2_sbe_ar2', 0);
    pairs = {'tik1', 'sbe_rw', 'lambda_tik1'; 'tik2', 'sbe_ar2', 'lambda_tik2'};
    for p = 1:size(pairs, 1)
        tn = pairs{p,1}; sn = pairs{p,2};
        if ~isfield(result.solvers, tn) || ~isfield(result.solvers, sn), continue; end
        T = result.solvers.(tn); S = result.solvers.(sn);
        if ~isfield(T, 'shat_all') || ~isfield(S, 'q_grid'), continue; end
        if isfield(S, 'shat_all'), SA = S.shat_all; else, SA = S.shat_allq; end
        lt = double(cfg.(pairs{p,3})(:));
        ls = 1 ./ double(S.q_grid(:));
        d = []; 
        for i = 1:numel(lt)
            j = find(abs(log(ls) - log(lt(i))) < 1e-8, 1);
            if isempty(j), continue; end
            A = T.shat_all(:,:,i); B = SA(:,:,j);
            if any(~isfinite(B(:))) || any(~isfinite(A(:))), continue; end
            d(end+1) = norm(A - B, 'fro') / max(norm(A, 'fro'), eps); %#ok<AGROW>
        end
        if ~isempty(d)
            E.([tn '_' sn]) = max(d);
            E.(['n_' tn '_' sn]) = numel(d);
        end
    end
end

function T = local_selection_table(result, cfg)
    names = string(fieldnames(result.solvers));
    n = numel(names);
    Solver = names; Criterion = strings(n,1);
    LambdaSelected = nan(n,1); LambdaOracle = nan(n,1);
    ErrSelected = nan(n,1); ErrOracle = nan(n,1); Ratio = nan(n,1);
    SelectedOnEdge = false(n,1); OracleOnEdge = false(n,1);
    for i = 1:n
        info = local_selection_info(names(i), result.solvers.(names(i)), cfg);
        ErrSelected(i) = info.err_sel; ErrOracle(i) = info.err_oracle;
        Ratio(i) = info.err_sel / info.err_oracle;
        if info.has_grid
            Criterion(i) = info.crit_name;
            LambdaSelected(i) = info.lambda(info.i_sel);
            LambdaOracle(i) = info.lambda(info.i_oracle);
            ng = numel(info.lambda);
            SelectedOnEdge(i) = any(info.i_sel == [1 ng]);
            OracleOnEdge(i) = any(info.i_oracle == [1 ng]);
        else
            Criterion(i) = "none";
        end
    end
    NInvalidQ = zeros(n,1);
    Sigma2Hat = nan(n,1);
    for i = 1:n
        Sout = result.solvers.(names(i));
        if isfield(Sout, 'ml') && isfield(Sout.ml, 'n_invalid')
            NInvalidQ(i) = Sout.ml.n_invalid;
        end
        if isfield(Sout, 'ml') && isfield(Sout.ml, 'sigma2_hat')
            Sigma2Hat(i) = Sout.ml.sigma2_hat;
        end
    end
    Coverage2sd = nan(n,1);
    T = table(Solver, Criterion, LambdaSelected, LambdaOracle, ...
        ErrSelected, ErrOracle, Ratio, SelectedOnEdge, OracleOnEdge, ...
        NInvalidQ, Sigma2Hat, Coverage2sd);

    % REVISION 3: the same solvers selected by the discrepancy principle.
    if isfield(result, 'selection_discrepancy')
        D = result.selection_discrepancy;
        for i = 1:n
            if ~isfield(D, char(names(i))), continue; end
            d = D.(char(names(i)));
            r = T(i,:);
            r.Criterion = "discrepancy" + string(ifelse_str(d.reached, "", ...
                " (not reached -> " + string(d.fallback) + ")"));
            r.LambdaSelected = d.lambda;
            r.ErrSelected = d.err;
            r.Ratio = d.err / r.ErrOracle;
            ng = numel(d.res2);
            r.SelectedOnEdge = any(d.i_sel == [1 ng]);
            r.Sigma2Hat = NaN;
            Sd = result.solvers.(char(names(i)));
            if isfield(Sd, 'discrepancy') && isfield(Sd.discrepancy, 'uncertainty')
                r.Sigma2Hat = Sd.discrepancy.uncertainty.sigma2;
                r.Coverage2sd = Sd.discrepancy.uncertainty.coverage_2sd;
            end
            T = [T; r]; %#ok<AGROW>
        end
        % Group rows per solver, keeping the solver order (sort is stable).
        [~, ~, g] = unique(T.Solver, 'stable');
        [~, idx] = sort(g);
        T = T(idx, :);
    end
    % REVISION 7: the same errors in the absolute frequency domain (primary
    % for Welch data at U > 0; equal to the columns above at U = 0).
    if isfield(result, 'absolute') && isfield(result.absolute, 'err_grid')
        A = result.absolute;
        T.ErrSelectedAbs = nan(height(T), 1);
        T.ErrOracleAbs = nan(height(T), 1);
        for i = 1:height(T)
            nm = char(T.Solver(i));
            if ~isfield(A.err_grid, nm), continue; end
            T.ErrOracleAbs(i) = A.err_oracle.(nm);
            if startsWith(T.Criterion(i), "discrepancy")
                T.ErrSelectedAbs(i) = A.err_sel.(nm);
            else
                T.ErrSelectedAbs(i) = A.err_heur.(nm);
            end
        end
    end
    if isfield(result, 'equivalence')
        T.EquivTik1 = repmat(result.equivalence.tik1_sbe_rw, height(T), 1);
        T.EquivTik2 = repmat(result.equivalence.tik2_sbe_ar2, height(T), 1);
    end
    if isfield(result, 'consistency')
        T.MisfitRatio = repmat(result.consistency.misfit_ratio, height(T), 1);
        T.CrimeErrTik0 = repmat(result.consistency.crime_err_tik0, height(T), 1);
        T.CrimeErrTik1 = repmat(result.consistency.crime_err_tik1, height(T), 1);
        if isfield(result.consistency, 'noisy_err_tik1')
            c = result.consistency;
            T.NoisyCrimeTik0Med = repmat(median(c.noisy_err_tik0), height(T), 1);
            T.NoisyCrimeTik1Med = repmat(median(c.noisy_err_tik1), height(T), 1);
            T.NoisyCrimeTik1Min = repmat(min(c.noisy_err_tik1), height(T), 1);
            T.NoisyCrimeTik1Max = repmat(max(c.noisy_err_tik1), height(T), 1);
        end
    end
end

function s = ifelse_str(c, a, b)
    if c, s = a; else, s = b; end
end

function S1 = local_integrate_beta(S, beta_rad)
    if numel(beta_rad) == 1
        S1 = S(:,1);
    else
        S1 = sum(S .* local_grid_spacing(beta_rad).', 2);
    end
end

function local_plot_case_results(result, out_dir, close_after, cfg)
    % Three figures per case:
    %   1. selection_curves.png  error vs lambda (left) and the selection
    %      criterion (right) per solver; o = oracle, * = selected, ^ = L-curve.
    %   2. integrated_selected_vs_oracle.png  truth, selected and oracle
    %      estimate per solver, on the same axes.
    %   3. directional_spectra.png (multidirectional only)  truth and the
    %      selected estimate of every solver, same colour scale.
    omega = result.inverse.omega_abs;
    beta = result.inverse.beta_deg;
    beta_rad = result.inverse.beta_rad;
    Strue = result.truth.sdir_on_inverse_grid;
    wlab = '\omega [rad/s]';
    if isfield(result.inverse, 'frequency_basis') && result.inverse.frequency_basis == "encounter"
        wlab = '\omega_e (encounter) [rad/s]';
    end
    S1_true = local_integrate_beta(Strue, beta_rad);
    names = string(fieldnames(result.solvers));
    infos = cell(numel(names),1);
    for i = 1:numel(names)
        infos{i} = local_selection_info(names(i), result.solvers.(names(i)), cfg);
    end
    case_id = char(result.case.id);
    % Primary selection for figures 2-3: discrepancy where available.
    primary = infos;
    for i = 1:numel(names)
        Sd = result.solvers.(names(i));
        if isfield(Sd, 'discrepancy')
            primary{i}.shat_sel = Sd.discrepancy.shat;
            primary{i}.err_sel = Sd.discrepancy.relerr;
        end
    end

    % --- 1. selection curves --------------------------------------------
    gi = find(cellfun(@(x) x.has_grid, infos));
    if ~isempty(gi)
        fig = figure('Color', 'w', 'Position', [50 50 1400 750]);
        tl = tiledlayout(2, ceil(numel(gi)/2), 'Padding', 'compact', 'TileSpacing', 'compact');
        title(tl, [case_id ' : hyperparameter selection'], 'Interpreter', 'none');
        for t = 1:numel(gi)
            info = infos{gi(t)};
            ax = nexttile; hold(ax, 'on');
            yyaxis(ax, 'left');
            plot(ax, info.lambda, info.err, '-', 'LineWidth', 1.4, 'DisplayName', 'error');
            plot(ax, info.lambda(info.i_oracle), info.err(info.i_oracle), 'o', ...
                'MarkerSize', 9, 'LineWidth', 1.5, 'DisplayName', 'oracle');
            plot(ax, info.lambda(info.i_sel), info.err(info.i_sel), 'p', ...
                'MarkerSize', 13, 'LineWidth', 1.5, 'DisplayName', 'selected');
            if isfield(result, 'selection_discrepancy') && ...
                    isfield(result.selection_discrepancy, char(info.name))
                jd = result.selection_discrepancy.(char(info.name)).i_sel;
                plot(ax, info.lambda(jd), info.err(jd), 'd', ...
                    'MarkerSize', 9, 'LineWidth', 1.3, 'DisplayName', 'discrepancy');
            end
            if ~isnan(info.i_lc)
                plot(ax, info.lambda(info.i_lc), info.err(info.i_lc), '^', ...
                    'MarkerSize', 8, 'LineWidth', 1.2, 'DisplayName', 'L-curve');
                ax_leg = ax;
            end
            set(ax, 'XScale', 'log', 'YScale', 'log');
            ylabel(ax, 'relative error');
            yyaxis(ax, 'right');
            c = info.crit;
            if info.crit_name == "GCV", c = log10(max(c, realmin)); end
            plot(ax, info.lambda, c, '--', 'LineWidth', 1.0, 'DisplayName', 'criterion (right axis)');
            set(ax, 'YScale', 'linear');
            ylabel(ax, info.crit_name);
            xlabel(ax, '\lambda  (SBE: 1/q)');
            grid(ax, 'on'); box(ax, 'on');
            title(ax, sprintf('%s: sel %.2g, oracle %.2g (x%.1f)', ...
                info.name, info.err_sel, info.err_oracle, info.err_sel/info.err_oracle), ...
                'Interpreter', 'none');
        end
        if ~exist('ax_leg', 'var'), ax_leg = ax; end
        lg = legend(ax_leg, 'Orientation', 'horizontal');
        lg.Layout.Tile = 'south';
        exportgraphics(fig, fullfile(out_dir, 'selection_curves.png'), 'Resolution', 150);
        if close_after, close(fig); end
    end

    % --- 2. integrated spectra: selected vs oracle -----------------------
    ylim_spec = [-0.3 1.3] * max(S1_true);
    fig = figure('Color', 'w', 'Position', [50 50 1400 750]);
    tl = tiledlayout(2, ceil(numel(names)/2), 'Padding', 'compact', 'TileSpacing', 'compact');
    title(tl, [case_id ' : integrated spectrum (y-axis fixed by truth; clipped curves leave the axes)'], ...
        'Interpreter', 'none');
    for i = 1:numel(names)
        info = primary{i};
        ax = nexttile; hold(ax, 'on');
        plot(ax, omega, S1_true, 'k-', 'LineWidth', 2.0);
        plot(ax, omega, local_integrate_beta(info.shat_sel, beta_rad), '-', 'LineWidth', 1.3);
        if info.has_grid
            plot(ax, omega, local_integrate_beta(info.shat_oracle, beta_rad), ':', 'LineWidth', 1.6);
        end
        yline(ax, 0, 'Color', [0.6 0.6 0.6]);
        ylim(ax, ylim_spec); xlim(ax, [min(omega) max(omega)]);
        grid(ax, 'on'); box(ax, 'on');
        xlabel(ax, wlab);
        title(ax, sprintf('%s: sel %.2g, oracle %.2g', info.name, info.err_sel, info.err_oracle), ...
            'Interpreter', 'none');
    end
    lg = legend(ax, {'truth', 'discrepancy', 'oracle'}, 'Orientation', 'horizontal');
    lg.Layout.Tile = 'south';
    exportgraphics(fig, fullfile(out_dir, 'integrated_selected_vs_oracle.png'), 'Resolution', 150);
    if close_after, close(fig); end

    % --- 3. directional spectra (multidirectional only) -------------------
    if numel(beta) > 1
        clim_dir = [0 max(Strue(:))];
        fig = figure('Color', 'w', 'Position', [50 50 1400 750]);
        tl = tiledlayout(2, ceil((numel(names)+1)/2), 'Padding', 'compact', 'TileSpacing', 'compact');
        title(tl, [case_id ' : directional spectrum, discrepancy selection (same colour scale)'], ...
            'Interpreter', 'none');
        ax = nexttile; imagesc(ax, beta, omega, Strue); axis(ax, 'xy');
        caxis(ax, clim_dir); title(ax, 'truth'); xlabel(ax, '\beta [deg]'); ylabel(ax, wlab);
        for i = 1:numel(names)
            ax = nexttile; imagesc(ax, beta, omega, primary{i}.shat_sel); axis(ax, 'xy');
            caxis(ax, clim_dir);
            title(ax, sprintf('%s (%.2g)', names(i), primary{i}.err_sel), 'Interpreter', 'none');
            xlabel(ax, '\beta [deg]');
        end
        cb = colorbar(ax); cb.Layout.Tile = 'east';
        exportgraphics(fig, fullfile(out_dir, 'directional_spectra.png'), 'Resolution', 150);
        if close_after, close(fig); end
    end

    % --- 4. SBE posterior uncertainty (discrepancy q) ----------------------
    sbe = names(ismember(names, ["sbe_rw", "sbe_ar2"]));
    has_u = arrayfun(@(nm) isfield(result.solvers.(char(nm)), 'discrepancy') && ...
        isfield(result.solvers.(char(nm)).discrepancy, 'uncertainty'), sbe);
    sbe = sbe(has_u);
    if ~isempty(sbe)
        multi = numel(beta) > 1;
        fig = figure('Color', 'w', 'Position', [50 50 1200 420*(1+multi)]);
        tl = tiledlayout(1+multi, numel(sbe), 'Padding', 'compact', 'TileSpacing', 'compact');
        title(tl, [strrep(case_id, '_', '\_') ' : SBE estimate with posterior \pm2\sigma (discrepancy q)'], ...
            'Interpreter', 'tex');
        [~, kp] = max(S1_true);
        for i = 1:numel(sbe)
            d = result.solvers.(char(sbe(i))).discrepancy;
            U = d.uncertainty;
            S1 = local_integrate_beta(d.shat, beta_rad);
            ax = nexttile(i); hold(ax, 'on');
            fill(ax, [omega(:); flipud(omega(:))], ...
                [S1 + 2*U.sd_integrated; flipud(S1 - 2*U.sd_integrated)], ...
                [0.3 0.5 0.9], 'FaceAlpha', 0.25, 'EdgeColor', 'none', ...
                'DisplayName', '\pm2\sigma');
            plot(ax, omega, S1, 'b-', 'LineWidth', 1.3, 'DisplayName', 'estimate');
            plot(ax, omega, S1_true, 'k-', 'LineWidth', 1.8, 'DisplayName', 'truth');
            yline(ax, 0, 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
            ylim(ax, ylim_spec); xlim(ax, [min(omega) max(omega)]);
            grid(ax, 'on'); box(ax, 'on'); xlabel(ax, wlab);
            title(ax, sprintf('%s: err %.2g, coverage %.0f%%, sigma2 %.2g', ...
                sbe(i), d.relerr, 100*U.coverage_2sd, U.sigma2), 'Interpreter', 'none');
            if i == 1, legend(ax, 'Location', 'northeast'); end
            if multi
                % Directional distribution at the peak frequency.
                ax = nexttile(numel(sbe) + i); hold(ax, 'on');
                errorbar(ax, beta, d.shat(kp,:), 2*U.sd(kp,:), 'bo-', ...
                    'LineWidth', 1.1, 'DisplayName', 'estimate \pm2\sigma');
                plot(ax, beta, Strue(kp,:), 'k-s', 'LineWidth', 1.6, 'DisplayName', 'truth');
                yline(ax, 0, 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
                grid(ax, 'on'); box(ax, 'on'); xlabel(ax, '\beta [deg]');
                title(ax, sprintf('%s at peak, omega = %.2f rad/s', sbe(i), omega(kp)), ...
                    'Interpreter', 'none');
                if i == 1, legend(ax, 'Location', 'best'); end
            end
        end
        exportgraphics(fig, fullfile(out_dir, 'sbe_uncertainty.png'), 'Resolution', 150);
        if close_after, close(fig); end
    end

    % 6. absolute_domain.png (encounter cases only): discrepancy estimate of
    %    every solver mapped to S(omega, beta) and integrated over heading,
    %    against the absolute truth; for multidirectional seas also the
    %    directional spectrum of each solver.
    if isfield(result, 'absolute') && ~result.absolute.identity
        A = result.absolute;
        Sa_true = local_integrate_beta(A.Strue, A.beta_rad);
        Sa_trm = local_integrate_beta(A.Strue_mapped_from_encounter, A.beta_rad);
        ok_names = names(arrayfun(@(n) isfield(A.err_sel, char(n)), names));
        multi = size(A.Strue, 2) > 1;
        fig = figure('Color', 'w', 'Position', [50 50 1500 820]);
        tl = tiledlayout(fig, 1 + multi, numel(ok_names) + multi, ...
            'Padding', 'compact', 'TileSpacing', 'compact');
        title(tl, sprintf(['%s : ABSOLUTE frequency domain (discrepancy selection); ' ...
            'map check %.3g'], case_id, A.map_check), 'Interpreter', 'none');
        if multi
            ax = nexttile(tl); imagesc(ax, A.beta_rad*180/pi, A.omega, A.Strue);
            axis(ax, 'xy'); clim_a = [0 max(A.Strue(:))]; caxis(ax, clim_a);
            title(ax, 'truth S(\omega,\beta)'); xlabel(ax, '\beta [deg]'); ylabel(ax, '\omega [rad/s]');
        end
        Sa_all = cell(numel(ok_names), 1);
        for i = 1:numel(ok_names)
            nm = char(ok_names(i));
            Sd = result.solvers.(nm);
            if isfield(Sd, 'discrepancy'), E = Sd.discrepancy.shat;
            elseif isfield(Sd, 'shat'), E = Sd.shat; else, continue; end
            Sa_all{i} = map_encounter_to_absolute(E, A.lines, A.a, A.omega);
            ax = nexttile(tl); hold(ax, 'on');
            plot(ax, A.omega, Sa_true, 'k-', 'LineWidth', 1.8, 'DisplayName', 'truth');
            plot(ax, A.omega, Sa_trm, 'k:', 'LineWidth', 1.2, 'DisplayName', 'truth, mapped from \omega_e');
            plot(ax, A.omega, local_integrate_beta(Sa_all{i}, A.beta_rad), '-', ...
                'Color', [0.85 0.33 0.1], 'LineWidth', 1.3, 'DisplayName', 'estimate');
            ylim(ax, [-0.3 1.3] * max(Sa_true)); grid(ax, 'on'); box(ax, 'on');
            xlabel(ax, '\omega [rad/s]');
            title(ax, sprintf('%s: %.2g (oracle %.2g)', nm, A.err_sel.(nm), A.err_oracle.(nm)), ...
                'Interpreter', 'none');
            if i == 1, legend(ax, 'Location', 'northeast'); end
        end
        if multi
            nexttile(tl);   % spacer under the truth column
            axis off;
            for i = 1:numel(ok_names)
                if isempty(Sa_all{i}), continue; end
                ax = nexttile(tl);
                imagesc(ax, A.beta_rad*180/pi, A.omega, Sa_all{i}); axis(ax, 'xy');
                caxis(ax, clim_a); xlabel(ax, '\beta [deg]');
                title(ax, char(ok_names(i)), 'Interpreter', 'none');
            end
        end
        exportgraphics(fig, fullfile(out_dir, 'absolute_domain.png'), 'Resolution', 150);
        if close_after, close(fig); end
    end

    % 5. model_consistency.png: is the data explained by the inverse model?
    if isfield(result, 'consistency')
        C = result.consistency;
        multi = size(Strue, 2) > 1;
        fig = figure('Color', 'w', 'Position', [80 80 1500 470]);
        tl = tiledlayout(fig, 1, 1 + 2*multi, 'TileSpacing', 'compact');
        title(tl, sprintf(['%s : truth misfit / sampling error = %.2f ; ' ...
            'crime + sampling error (oracle, median): Tik-0 %.3f, Tik-1 %.3f'], char(result.case.id), ...
            C.misfit_ratio, median(C.noisy_err_tik0), median(C.noisy_err_tik1)), 'Interpreter', 'none');
        ax = nexttile(tl); hold(ax, 'on');
        semilogy(ax, omega, C.b_line, 'Color', [0.6 0.6 0.6], 'DisplayName', '||b_k|| (data)');
        semilogy(ax, omega, C.res_line, 'r-', 'LineWidth', 1.3, 'DisplayName', '||A_k s_{true} - b_k||');
        semilogy(ax, omega, C.delta_line, 'k--', 'LineWidth', 1.3, 'DisplayName', 'expected sampling error');
        set(ax, 'YScale', 'log'); grid(ax, 'on'); box(ax, 'on');
        xlabel(ax, wlab); legend(ax, 'Location', 'northeast');
        title(ax, 'red above dashed = model error at that line');
        if multi
            clim_dir = [0, max(Strue(:))];
            ax = nexttile(tl);
            imagesc(ax, beta, omega, Strue); axis(ax, 'xy'); caxis(ax, clim_dir);
            title(ax, 'truth'); xlabel(ax, '\beta [deg]'); ylabel(ax, wlab);
            ax = nexttile(tl);
            imagesc(ax, beta, omega, C.noisy_shat_tik1); axis(ax, 'xy'); caxis(ax, clim_dir);
            title(ax, sprintf('Tik-1, data = A s_{true} + sampling error (%.3f)', C.noisy_err_tik1(1)));
            xlabel(ax, '\beta [deg]'); colorbar(ax);
        end
        exportgraphics(fig, fullfile(out_dir, 'model_consistency.png'), 'Resolution', 150);
        if close_after, close(fig); end
    end
end
