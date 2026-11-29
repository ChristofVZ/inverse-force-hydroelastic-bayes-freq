% ==========================================================================
% Forward Problem (FP) — Step 01
%
% File:
%   script_forward_problem_01_define_settings.m
%
% Purpose:
%   Define settings for the forward-response/covariance generation pipeline.
%
% Design
% ------
%   Pipeline 1 has already produced the model ingredients needed by the
%   forward problem:
%
%     - Script 08: directional wave-force RAOs on the absolute wave grid
%     - Script 09: sea-state-dependent modal wave-force inputs
%     - Script 10: one vessel forward-operator ingredient file per speed
%
%   FP01 does not compute responses. It only defines paths, requested truth
%   cases, sensor recipes, noise settings, and consistency checks.
%
% Expected Pipeline 1 files
% -------------------------
%   data/01_beam_model/data_beam_model_01_time_frequency_axis.mat
%   data/01_beam_model/data_beam_model_01_sea_state_and_encounter.mat
%   data/01_beam_model/data_beam_model_08_wave_force_rao_directional.mat
%   data/01_beam_model/data_beam_model_09_wave_forces_directional.mat
%   data/01_beam_model/data_beam_model_10_forward_operator_U###_directional.mat
%
% Output
% ------
%   data/02_solve_forward_problem/data_forward_problem_01_settings_<tag>.mat
% ========================================================================== 

clearvars; close all; clc;

fprintf('============================================================\n');
fprintf('FP01: define forward-problem settings\n');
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
marker = '.project-root.txt';
while true
    if isfile(fullfile(repo_root, marker))
        break;
    end
    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error("Repository root not found. Expected '%s' in a parent folder.", marker);
    end
    repo_root = parent;
end

%% Canonical paths
paths = struct();
paths.repo_root = repo_root;
paths.data_root = fullfile(repo_root, 'data');
paths.data_beam_root = fullfile(paths.data_root, '01_beam_model');
paths.data_fp_root = fullfile(paths.data_root, '02_solve_forward_problem');
if ~isfolder(paths.data_fp_root), mkdir(paths.data_fp_root); end

paths.tf_file = fullfile(paths.data_beam_root, 'data_beam_model_01_time_frequency_axis.mat');
paths.sea_state_file = fullfile(paths.data_beam_root, 'data_beam_model_01_sea_state_and_encounter.mat');
paths.wave_force_rao_directional_file = fullfile(paths.data_beam_root, 'data_beam_model_08_wave_force_rao_directional.mat');
paths.wave_forces_directional_file = fullfile(paths.data_beam_root, 'data_beam_model_09_wave_forces_directional.mat');

% Forward-operator convention from Pipeline 1 Script 10.
paths.forward_operator_dir = paths.data_beam_root;
paths.forward_operator_file_template = 'data_beam_model_10_forward_operator_U%03.0f_directional.mat';

%% Required Pipeline 1 files
local_assert_file(paths.tf_file);
local_assert_file(paths.sea_state_file);
local_assert_file(paths.wave_force_rao_directional_file);
local_assert_file(paths.wave_forces_directional_file);

%% Load Script 01 axes and sea/encounter definitions
T = load(paths.tf_file, 'tf');
if ~isfield(T, 'tf') || ~isstruct(T.tf)
    error('Expected struct tf in %s', paths.tf_file);
end
tf = T.tf;

SEA = load(paths.sea_state_file, 'sea_state', 'sea_state_library', 'encounter', 'freq', 'study');
if ~isfield(SEA, 'encounter') || ~isstruct(SEA.encounter)
    error('Expected struct encounter in %s', paths.sea_state_file);
end
encounter = SEA.encounter;

if isfield(SEA, 'sea_state_library') && isstruct(SEA.sea_state_library)
    sea_state_library = SEA.sea_state_library;
elseif isfield(SEA, 'sea_state') && isstruct(SEA.sea_state)
    sea_state_library = struct();
    sea_state_library.active_case_name = string(SEA.sea_state.active_case_name);
    sea_state_library.case_names = string(SEA.sea_state.name);
    sea_state_library.cases = SEA.sea_state;
else
    error('Expected sea_state_library or sea_state in %s.', paths.sea_state_file);
end

%% Load Script 09 directional RAO grid
R9 = load(paths.wave_force_rao_directional_file, 'wave_force_rao_directional');
if ~isfield(R9, 'wave_force_rao_directional') || ~isstruct(R9.wave_force_rao_directional)
    error('Expected struct wave_force_rao_directional in %s.', paths.wave_force_rao_directional_file);
end
rao = R9.wave_force_rao_directional;

required_rao_fields = {'omega_abs', 'f_abs', 'beta_deg', 'beta_rad', 'G_beta_abs'};
local_assert_struct_fields(rao, required_rao_fields, 'wave_force_rao_directional');

omega_abs = double(rao.omega_abs(:));
f_abs = double(rao.f_abs(:));
beta_deg = double(rao.beta_deg(:).');
beta_rad = double(rao.beta_rad(:).');
G_beta_abs = rao.G_beta_abs;

if numel(f_abs) ~= numel(omega_abs) || max(abs(f_abs(:) - omega_abs(:)/(2*pi))) > 1e-10
    error('Script 09 f_abs is inconsistent with omega_abs/(2*pi).');
end
if size(G_beta_abs, 1) ~= numel(omega_abs) || size(G_beta_abs, 2) ~= numel(beta_deg)
    error('G_beta_abs dimensions are inconsistent with omega_abs/beta_deg.');
end

Nm_from_rao = size(G_beta_abs, 3);

%% Load Script 10 wave-force cases and check grid compatibility
R10 = load(paths.wave_forces_directional_file, 'wave_forces_directional');
if ~isfield(R10, 'wave_forces_directional') || ~isstruct(R10.wave_forces_directional)
    error('Expected struct wave_forces_directional in %s.', paths.wave_forces_directional_file);
end
wave_forces_directional = R10.wave_forces_directional;

local_assert_struct_fields(wave_forces_directional, {'omega_abs', 'beta_deg', 'cases'}, 'wave_forces_directional');
if numel(wave_forces_directional.omega_abs(:)) ~= numel(omega_abs) || ...
        max(abs(double(wave_forces_directional.omega_abs(:)) - omega_abs)) > 1e-10
    error('Script 10 omega_abs does not match Script 09 omega_abs.');
end
if numel(wave_forces_directional.beta_deg(:)) ~= numel(beta_deg) || ...
        max(abs(double(wave_forces_directional.beta_deg(:)) - beta_deg(:))) > 1e-10
    error('Script 10 beta_deg does not match Script 09 beta_deg.');
end

sea_cases = wave_forces_directional.cases(:);
sea_case_names = strings(numel(sea_cases), 1);
for i = 1:numel(sea_cases)
    if isfield(sea_cases(i), 'name')
        sea_case_names(i) = string(sea_cases(i).name);
    else
        sea_case_names(i) = "case" + i;
    end
end

%% Speeds from Script 01 encounter settings
if isfield(encounter, 'U_list') && ~isempty(encounter.U_list)
    U_list = double(encounter.U_list(:).');
else
    U_list = [0 5 10];
end

%% Check forward-operator files and choose reference for sensor placement
for iU = 1:numel(U_list)
    f_op = fullfile(paths.forward_operator_dir, sprintf(paths.forward_operator_file_template, U_list(iU)));
    if ~isfile(f_op)
        error('Missing directional forward operator for U=%.3g:\n  %s\nRun Pipeline 1 Script 11 first.', U_list(iU), f_op);
    end

    F = load(f_op, 'forward');
    if ~isfield(F, 'forward') || ~isstruct(F.forward)
        error('Forward-operator file must contain struct forward: %s', f_op);
    end

    local_check_forward_operator_compatibility(F.forward, omega_abs, beta_deg, Nm_from_rao, f_op);
end

% Use highest requested speed as the reference for sensor placement, because it
% is usually the most dynamically demanding case.
paths.forward_operator_reference_file = fullfile(paths.forward_operator_dir, ...
    sprintf(paths.forward_operator_file_template, U_list(end)));

Sref = load(paths.forward_operator_reference_file, 'forward');
forward_ref = Sref.forward;
Nm = local_get_forward_Nm(forward_ref);

%% Directional truth settings
if isfield(encounter, 'beta_mean_deg') && ~isempty(encounter.beta_mean_deg)
    beta_mean_deg = double(encounter.beta_mean_deg);
elseif isfield(encounter, 'beta_deg') && ~isempty(encounter.beta_deg)
    beta_mean_deg = double(encounter.beta_deg);
else
    beta_mean_deg = 180;
end

if isfield(encounter, 'spreading_s') && ~isempty(encounter.spreading_s)
    spreading_s = double(encounter.spreading_s);
else
    spreading_s = 2;
end

%% Settings
settings = struct();
settings.tag = "default";

settings.rng = struct();
settings.rng.seed = 12345;
settings.rng.method = 'twister';

settings.frequency = struct();
settings.frequency.omega_abs = omega_abs;
settings.frequency.f_abs = f_abs;
settings.frequency.omega_min = min(omega_abs);
settings.frequency.omega_max = max(omega_abs);
settings.frequency.source = "Pipeline 1 Script 08 wave_force_rao_directional.omega_abs";

settings.direction = struct();
settings.direction.beta_deg = beta_deg;
settings.direction.beta_rad = beta_rad;
settings.direction.beta_mean_deg = beta_mean_deg;
settings.direction.spreading_s = spreading_s;
settings.direction.source = "Pipeline 1 Script 08 / Script 01 encounter settings";

settings.sea_state = struct();
settings.sea_state.library = sea_state_library;
settings.sea_state.case_names = sea_case_names;
settings.sea_state.n_cases = numel(sea_case_names);
settings.sea_state.wave_forces_file = paths.wave_forces_directional_file;

settings.truth = struct();
settings.truth.U_list = U_list;
settings.truth.sea_case_names = sea_case_names;
settings.truth.case_types = ["unidirectional", "multidirectional"];
settings.truth.beta_deg = beta_deg;
settings.truth.beta_mean_deg = beta_mean_deg;
settings.truth.spreading_s = spreading_s;

% Noise and finite-realization covariance settings.
settings.noise = struct();
settings.noise.active_model = "finite_realization_frequency_domain";
settings.noise.available_models = [ ...
    "finite_realization_frequency_domain", ...
    "deterministic_expected_covariance" ...
];
settings.noise.snr_db_list = [Inf 30 20 10 5];
settings.noise.min_signal_power = 1e-30;
settings.noise.realization = struct();
% Number of averaged snapshots N_r per frequency line (= number of
% independent Welch segments in the idealised limit). FP03 saves one data
% set for every value in the list. The values are nested: N_r = 5 uses the
% first 5 of the 100 snapshots, and so on, so the only difference between
% the data sets is the number of averages.
% The default value keeps the original file names, so the inverse pipeline
% needs no change for the main study. Other values get the suffix _Nr###.
settings.noise.realization.n_covariance_realizations = 100;            % default
settings.noise.realization.n_covariance_realizations_list = [5 20 100];
% Amplitude model of each wave component in one snapshot:
%   "gaussian"      complex Gaussian amplitude (Rayleigh modulus, uniform
%                   phase). This is the Gaussian sea: the sample cross-
%                   spectrum has the usual chi-square (Wishart) scatter.
%   "random_phase"  fixed amplitude sqrt(p), uniform phase (old default).
%                   For a unidirectional sea this makes y*y' identical in
%                   every snapshot, so averaging only reduces sensor noise.
settings.noise.realization.amplitude_model = "gaussian";
settings.noise.realization.phase_model = "independent_uniform";
settings.noise.realization.noise_model = ...
    "white_gaussian_time_equivalent_uncorrelated_channels";

% Save a small number of representative time histories for Pipeline 3 noise
% estimation tests. These time histories are not used to estimate Syy in FP03.
settings.time_series = struct();
settings.time_series.enabled = true;
settings.time_series.fs = 20.0;
settings.time_series.duration_s = 600.0;
settings.time_series.n_saved_realizations = 1;
settings.time_series.sensor_config_indices = 1;
settings.time_series.save_snr_db = settings.noise.snr_db_list;
settings.time_series.store_components = true;

% REVISION 5/6: Welch measurement (all speeds; lines in ENCOUNTER frequency,
% equal to the absolute lines at U = 0). FP03 then also
% writes data sets "..._welch" next to the snapshot data:
%   truth   one Gaussian wave component per FFT bin of the whole record
%           (about 50 components per measurement line), i.e. finer than
%           the measurement and not aligned with it;
%   record  sensor time series at settings.time_series.fs plus white noise;
%   Welch   segments of 2*pi/dOmega (about 368 s), window and overlap below,
%           cross-spectra evaluated at the 240 measurement lines.
% n_segments_list plays the role of N_r (nested: first N segments).
settings.measurement = struct();
settings.measurement.welch = struct( ...
    'enabled', true, ...
    'U_list', [0 5 10], ...
    'omega_e_max', 6.0, ...         % highest encounter line [rad/s] at U > 0
    'window', "hann", ...           % "hann" or "rectangular"
    'overlap', 0.5, ...
    'n_segments_list', [5 20 100]);

settings.noise.notes = [ ...
    "Syy_measured and Ryy_noise_sample are finite-realization sample covariances. ", ...
    "Ryy_noise_expected is implied by the selected time-domain white-noise variance." ...
];

settings.modes = struct();
settings.modes.m_default = Nm;
settings.modes.m_max = Nm;
settings.modes.mode_keep_default = 1:Nm;

% Default sensor recipe. FP02 may add more recipes here.
settings.sensor_recipes = [
    struct( ...
        'name', "acc_only_m8_n8_avoid_nodes", ...
        'type', "recipe_acc_only", ...
        'params', struct('n_acc', 8, 'placement_strategy', "avoid_nodes"), ...
        'm_keep', min(8, Nm), ...
        'mode_keep', 1:min(8, Nm) )
];

settings.diagnostics = struct();
settings.diagnostics.compute_mac = true;
settings.diagnostics.compute_rank = true;
settings.diagnostics.compute_cond = true;

settings.pipeline_inputs = struct();
settings.pipeline_inputs.forward_operator_file_template = paths.forward_operator_file_template;
settings.pipeline_inputs.forward_operator_reference_file = paths.forward_operator_reference_file;
settings.pipeline_inputs.wave_force_rao_directional_file = paths.wave_force_rao_directional_file;
settings.pipeline_inputs.wave_forces_directional_file = paths.wave_forces_directional_file;
settings.pipeline_inputs.tf_file = paths.tf_file;
settings.pipeline_inputs.sea_state_file = paths.sea_state_file;

%% Save
settings_file = fullfile(paths.data_fp_root, "data_forward_problem_01_settings_" + settings.tag + ".mat");
if isfile(settings_file), delete(settings_file); end
save(settings_file, 'settings', 'paths', '-v7.3');

fprintf('FP01 complete. Saved:\n  %s\n', settings_file);
fprintf('Reference forward operator:\n  %s\n', paths.forward_operator_reference_file);
fprintf('U cases: %s\n', mat2str(settings.truth.U_list));
fprintf('Sea cases: %s\n', strjoin(cellstr(settings.truth.sea_case_names), ', '));
fprintf('Truth case types: %s\n', strjoin(cellstr(settings.truth.case_types), ', '));
fprintf('SNR cases: %s dB\n', mat2str(settings.noise.snr_db_list));
fprintf('Frequency grid: [%.6g, %.6g] rad/s, Nw=%d\n', min(omega_abs), max(omega_abs), numel(omega_abs));
fprintf('Directional beta range: [%.3g, %.3g] deg, Nbeta=%d\n', min(beta_deg), max(beta_deg), numel(beta_deg));
fprintf('Modes: Nm=%d\n', Nm);

%% Local helpers
function local_assert_file(p)
    if ~isfile(p)
        error('Missing required file: %s', p);
    end
end

function local_assert_struct_fields(S, fields, label)
    for ii = 1:numel(fields)
        if ~isfield(S, fields{ii})
            error('%s is missing required field: %s', label, fields{ii});
        end
    end
end

function Nm = local_get_forward_Nm(forward)
    if isfield(forward, 'Nm') && ~isempty(forward.Nm)
        Nm = double(forward.Nm);
    elseif isfield(forward, 'Phi_disp')
        Nm = size(forward.Phi_disp, 2);
    elseif isfield(forward, 'H_modal_abs_beta')
        Nm = size(forward.H_modal_abs_beta, 3);
    else
        error('Could not determine modal dimension Nm from forward operator.');
    end
end

function local_check_forward_operator_compatibility(forward, omega_abs, beta_deg, Nm_from_rao, source_file)
    if ~isfield(forward, 'omega_abs')
        error('forward.omega_abs missing in %s.', source_file);
    end
    if numel(forward.omega_abs(:)) ~= numel(omega_abs) || ...
            max(abs(double(forward.omega_abs(:)) - omega_abs(:))) > 1e-10
        error('forward.omega_abs does not match Script 09 omega_abs in %s.', source_file);
    end

    if ~isfield(forward, 'beta_deg')
        error('forward.beta_deg missing in %s.', source_file);
    end
    if numel(forward.beta_deg(:)) ~= numel(beta_deg) || ...
            max(abs(double(forward.beta_deg(:)) - beta_deg(:))) > 1e-10
        error('forward.beta_deg does not match Script 09 beta_deg in %s.', source_file);
    end

    if ~isfield(forward, 'Phi_disp') || ~isfield(forward, 'Phi_strain')
        error('forward must contain Phi_disp and Phi_strain in %s.', source_file);
    end

    Nm = local_get_forward_Nm(forward);
    if Nm ~= Nm_from_rao
        error('Modal dimension mismatch in %s: forward Nm=%d, RAO Nm=%d.', source_file, Nm, Nm_from_rao);
    end

    % New preferred names. Allow old names only with a warning, so FP01 can
    % diagnose stale Script 11 outputs clearly.
    has_new = isfield(forward, 'H_modal_abs_beta') && ...
              isfield(forward, 'omega_enc_abs_beta') && ...
              isfield(forward, 'valid_enc_abs_beta');
    has_old = isfield(forward, 'H_modal_enc') && ...
              isfield(forward, 'omega_enc') && ...
              isfield(forward, 'valid_enc');

    if ~has_new && has_old
        warning(['%s uses old Script 11 field names. Prefer rerunning revised Script 11 so that ', ...
                 'forward contains H_modal_abs_beta, omega_enc_abs_beta, and valid_enc_abs_beta.'], source_file);
    elseif ~has_new
        error(['Forward operator in %s must contain revised fields ', ...
               'H_modal_abs_beta, omega_enc_abs_beta, and valid_enc_abs_beta.'], source_file);
    end
end
