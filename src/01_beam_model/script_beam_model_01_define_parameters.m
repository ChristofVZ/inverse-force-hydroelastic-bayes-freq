% ==========================================================================
% Pipeline 1 — Step 01
%
% File:     script_beam_model_01_define_parameters.m
% Purpose:  Define the beam parameters and the numerical policy used by the
%           hydroelastic model-generation pipeline.
%
% Design decisions in this version
% --------------------------------
% 1. Pipeline 1 is NOT controlled by one active sea state.  It defines a
%    study envelope with Tp = [5, 9, 15] s and U = [0, 5, 10] m/s.
%
% 2. Diffraction / excitation RAOs use ABSOLUTE wave frequency.  Their
%    frequency support is therefore obtained directly from the JONSWAP energy
%    support of the chosen sea states.  Forward speed is not used for this
%    support calculation.
%
% 3. Radiation coefficients and response evaluation use ENCOUNTER frequency.
%    Their frequency support is obtained by mapping the JONSWAP support to
%    encounter frequency for the selected speeds and the support heading
%    beta = 180 deg (head waves).
%
% 4. The radiation frequency grid is a single power-law grid over the full
%    encounter support.  The exponent is chosen so that roughly a prescribed
%    fraction of points lie below omega_mesh_ref = 5 rad/s.  This keeps the
%    grid dense where the trusted/important behaviour is expected, while still
%    sampling the high-frequency tail sparsely.
%
% 5. The theoretical mesh required by the 8-panels-per-wavelength rule is
%    calculated from the FULL encounter support and stored.  This will usually
%    be infeasible.  Therefore Script 01 also stores candidate practical mesh
%    resolutions for a convergence study and a provisional active resolution.
%
% 6. Script 03 uses params.mesh.capytaine.active_resolution by default.
%    Script 03b generates the candidate convergence meshes.
%    Script 03c selects the final production mesh after inspection.
%
% Writes (MAT):
%   - data/01_beam_model/data_beam_model_01_beam_parameters.mat
%   - data/01_beam_model/data_beam_model_01_time_frequency_axis.mat
%   - data/01_beam_model/data_beam_model_01_sea_state_and_encounter.mat
%
% Main downstream fields:
%   freq.omega_wave_grid                     -> Script 06 excitation RAOs
%   freq.omega_rad_solve_grid                -> Script 05 radiation coefficients
%   freq.omega_response_grid                 -> response / FRF evaluation
%   params.mesh.capytaine.active_resolution  -> Script 03 production mesh
%   params.mesh.capytaine.convergence_resolutions -> Script 03b candidate meshes
% ===========================================================================

%% Housekeeping
clearvars; close all; clc;

fprintf('============================================================\n');
fprintf('SCRIPT 01: beam parameters + frequency/mesh policy\n');
fprintf('============================================================\n');

%% Locate repository root via marker file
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
        break
    end
    parent = fileparts(repo_root);
    if strcmp(parent, repo_root)
        error('Could not find project root above: %s', start_dir);
    end
    repo_root = parent;
end

data_beam = fullfile(repo_root, 'data', '01_beam_model');
if ~isfolder(data_beam), mkdir(data_beam); end

%% Output files
out_params  = fullfile(data_beam, 'data_beam_model_01_beam_parameters.mat');
out_tf      = fullfile(data_beam, 'data_beam_model_01_time_frequency_axis.mat');
out_sea_enc = fullfile(data_beam, 'data_beam_model_01_sea_state_and_encounter.mat');

%% Beam/FE parameters
params = struct();
params.Ne = 401;

params.geometry = struct();
params.geometry.L  = 200.0;      % [m]
params.geometry.R  = 10.0;       % [m]
params.geometry.tt = 0.0017;     % [m]
params.xn = linspace(-params.geometry.L/2, params.geometry.L/2, params.Ne + 1);

R  = params.geometry.R;
tt = params.geometry.tt;
Ne = params.Ne;

params.section = struct();
params.section.I = (pi/4) * (R.^4 - (R-tt).^4) * ones(1, Ne);
params.section.A =  pi    * (R.^2 - (R-tt).^2) * ones(1, Ne);

params.material = struct();
params.material.E   = 200e9 * ones(1, Ne);
params.material.rho = 1.5e6 * ones(1, Ne);
params.material.nu  = 0.3;

params.bc        = 'free-free';
params.beam_type = 'Euler-Bernoulli';

params.modal = struct();
params.modal.max_num_modes = 8;
params.modal.zeta = [0.020 0.020 0.025 0.030 0.040 0.055 0.075 0.100];
params.modal.zeta_const = params.modal.zeta(1);  % legacy fallback only
params.modal.damping_model = "prescribed_increasing_modal_zeta";
params.modal.notes = "Use modal.zeta as a per- damping vector in Script 02.";

%% Environment and study envelope
study = struct();
env = struct();
env.g = 9.81;
env.depth = inf;

study.sea_model = "jonswap";
study.Hs = 3.0;
study.gamma = 3.3;
study.Tp_list = [5 9 15];
study.case_names = "Tp" + string(study.Tp_list) + "s";
study.active_case_name = "Tp9s";       % legacy/default case only

study.U_list = [0 5 10];
study.support_beta_deg = 180;           % support heading: head waves
study.directional_beta_deg = 90:1:270;  % stored for later directional studies
study.beta_mean_deg = 180;
study.spreading_s = 2;

%% Numerical frequency policy
freq_cfg = struct();

% JONSWAP support extraction.
% These values are only used to identify the energy support of each sea state.
freq_cfg.Nw_full = 8192;
freq_cfg.omega_scan_min = 1e-4;       % [rad/s] numerical integration lower bound
freq_cfg.omega_scan_max = 8.0;        % [rad/s] safely above Tp=5 support
freq_cfg.energy_fraction_lo = 0.005;
freq_cfg.energy_fraction_hi = 0.995;

% Diffraction / excitation RAO grid over absolute wave frequency.
freq_cfg.n_wave_grid = 240;
freq_cfg.wave_grid_exponent = 1.0;

% Radiation grid over encounter frequency.  One power-law grid is used over
% the full encounter support.  The exponent is selected so that about 80% of
% radiation frequencies lie below omega_mesh_ref.
freq_cfg.n_rad_solve_grid = 80;
freq_cfg.omega_mesh_ref = 5.0;                  % [rad/s] trusted low/mid band
freq_cfg.target_fraction_below_mesh_ref = 0.80; % desired fraction of rad points below omega_mesh_ref
freq_cfg.min_rad_grid_exponent = 1.0;
freq_cfg.max_rad_grid_exponent = 8.0;

% Response grid currently equals the radiation solve grid.  If later you want
% extrapolation beyond the direct solve, add a separate sparse tail here.
freq_cfg.response_grid_equals_rad_grid = true;

%% Build sea-state library and wave-frequency support
sea_cases = repmat(struct(), 1, numel(study.Tp_list));
omega_wave_min_all = inf;
omega_wave_max_all = -inf;
omega_enc_all = [];

for ic = 1:numel(study.Tp_list)
    sea_cases(ic).name  = study.case_names(ic);
    sea_cases(ic).model = study.sea_model;
    sea_cases(ic).Hs    = study.Hs;
    sea_cases(ic).Tp    = study.Tp_list(ic);
    sea_cases(ic).gamma = study.gamma;
    sea_cases(ic).env   = env;
    sea_cases(ic).omega_p = 2*pi/sea_cases(ic).Tp;

    omega_abs_full = linspace(freq_cfg.omega_scan_min, freq_cfg.omega_scan_max, freq_cfg.Nw_full).';
    S_full = local_jonswap_omega(omega_abs_full, sea_cases(ic).Hs, sea_cases(ic).Tp, sea_cases(ic).gamma, env.g);

    m0_full = trapz(omega_abs_full, S_full);
    if ~(isfinite(m0_full) && m0_full > 0)
        error('JONSWAP integration failed for case %s.', sea_cases(ic).name);
    end
    cdf_full = cumtrapz(omega_abs_full, S_full) ./ m0_full;
    idx = cdf_full >= freq_cfg.energy_fraction_lo & cdf_full <= freq_cfg.energy_fraction_hi;
    if ~any(idx)
        error('No energy-band frequencies selected for case %s.', sea_cases(ic).name);
    end

    omega_abs = omega_abs_full(idx);
    S_eta_abs = S_full(idx);
    k_abs = local_wavenumber_deep(omega_abs, env.g);

    sea_cases(ic).omega_abs_full = omega_abs_full;
    sea_cases(ic).S_eta_abs_full = S_full;
    sea_cases(ic).energy_cdf_abs_full = cdf_full;
    sea_cases(ic).m0_abs_full = m0_full;
    sea_cases(ic).Hs_check = 4*sqrt(m0_full);
    sea_cases(ic).idx_energy_band = idx;

    sea_cases(ic).omega_abs = omega_abs;
    sea_cases(ic).f_abs = omega_abs/(2*pi);
    sea_cases(ic).S_eta_abs = S_eta_abs;
    sea_cases(ic).k_abs = k_abs;
    sea_cases(ic).omega_min = omega_abs(1);
    sea_cases(ic).omega_max = omega_abs(end);
    sea_cases(ic).f_min = sea_cases(ic).omega_min/(2*pi);
    sea_cases(ic).f_max = sea_cases(ic).omega_max/(2*pi);

    omega_wave_min_all = min(omega_wave_min_all, sea_cases(ic).omega_min);
    omega_wave_max_all = max(omega_wave_max_all, sea_cases(ic).omega_max);

    % Encounter support for radiation/response: head waves only for support.
    for iU = 1:numel(study.U_list)
        U = study.U_list(iU);
        omega_enc = omega_abs - k_abs .* U .* cosd(study.support_beta_deg);
        omega_enc_all = [omega_enc_all; omega_enc(isfinite(omega_enc) & omega_enc > 0)]; %#ok<AGROW>
    end

    fprintf('Sea case %-5s: wave support %.4f..%.4f rad/s\n', ...
        sea_cases(ic).name, sea_cases(ic).omega_min, sea_cases(ic).omega_max);
end

omega_enc_all = omega_enc_all(isfinite(omega_enc_all) & omega_enc_all > 0);
if isempty(omega_enc_all)
    error('No positive encounter frequencies found for study envelope.');
end

%% Frequency grids
freq = struct();
freq.cfg = freq_cfg;
freq.study = study;
freq.env = env;

freq.omega_wave_min = omega_wave_min_all;
freq.omega_wave_max = omega_wave_max_all;
freq.f_wave_min = freq.omega_wave_min/(2*pi);
freq.f_wave_max = freq.omega_wave_max/(2*pi);
freq.omega_wave_grid = local_powerlaw_grid(freq.omega_wave_min, freq.omega_wave_max, ...
    freq_cfg.n_wave_grid, freq_cfg.wave_grid_exponent);

freq.omega_response_min = min(omega_enc_all);
freq.omega_response_max = max(omega_enc_all);
freq.f_response_min = freq.omega_response_min/(2*pi);
freq.f_response_max = freq.omega_response_max/(2*pi);

freq.omega_mesh_ref = min(freq_cfg.omega_mesh_ref, freq.omega_response_max);
frac_range = (freq.omega_mesh_ref - freq.omega_response_min) / ...
             (freq.omega_response_max - freq.omega_response_min);
frac_range = local_clamp_scalar(frac_range, 1e-6, 1-1e-6);

% For grid omega = omega_min + (omega_max-omega_min)*x^p,
% the fraction of points below omega_mesh_ref is approximately x_ref, where
% x_ref = frac_range^(1/p).  Choose p so x_ref equals the target fraction.
if freq.omega_mesh_ref <= freq.omega_response_min || freq.omega_response_max <= freq.omega_response_min
    rad_power_exponent = 1.0;
else
    rad_power_exponent = log(frac_range) / log(freq_cfg.target_fraction_below_mesh_ref);
    rad_power_exponent = local_clamp_scalar(rad_power_exponent, ...
        freq_cfg.min_rad_grid_exponent, freq_cfg.max_rad_grid_exponent);
end
freq.rad_grid_exponent = rad_power_exponent;
freq.omega_rad_solve_grid = local_powerlaw_grid(freq.omega_response_min, freq.omega_response_max, ...
    freq_cfg.n_rad_solve_grid, freq.rad_grid_exponent);
freq.omega_response_grid = freq.omega_rad_solve_grid;

freq.mesh_underresolved_mask = freq.omega_rad_solve_grid > freq.omega_mesh_ref;
freq.fraction_rad_points_below_mesh_ref = mean(freq.omega_rad_solve_grid <= freq.omega_mesh_ref);
freq.notes = struct();
freq.notes.wave_grid = "Use omega_wave_grid for diffraction/excitation RAOs.";
freq.notes.rad_grid = "Use omega_rad_solve_grid for radiation coefficients. Grid is power-law dense near low frequencies.";
freq.notes.mesh_ref = "Mesh is sized from omega_mesh_ref; frequencies above this are solved but flagged lower-confidence.";

%% Mesh policy
mesh_cfg = struct();
mesh_cfg.panels_per_wavelength = 8;
mesh_cfg.required_mesh_omega_ref_policy = "full encounter response support";
mesh_cfg.trusted_mesh_omega_ref = freq.omega_mesh_ref;
mesh_cfg.convention = "Capytaine horizontal cylinder resolution = (nr, ntheta, nx)";

% Candidate practical meshes for optional convergence study.
mesh_cfg.convergence_resolutions = [
    20 30 300
    30 40 400
    30 50 500
    30 50 600
];
mesh_cfg.convergence_case_names = ["coarse"; "medium"; "fine"; "finer"];
mesh_cfg.active_resolution = [30 50 500];
mesh_cfg.active_case_name = "fine";

% Lightweight convergence frequency set.  The intended convergence metrics are
% heave, pitch, 2nVB and 3nVB over the low-frequency range where the mesh is
% expected to be most meaningful.
mesh_cfg.convergence_omega_min = 0.2;
mesh_cfg.convergence_omega_max = 2.0;
mesh_cfg.convergence_n_omega = 25;
mesh_cfg.convergence_mode_indices = 1:4;
mesh_cfg.convergence_mode_names = ["mode01","mode02","mode03","mode04"];
mesh_cfg.convergence_requires_modal_interpolation = true;
mesh_cfg.convergence_requires_limited_radiation_solve = true;
mesh_cfg.convergence_output_dir = "data_beam_model_03b_mesh_convergence";
mesh_cfg.selection_file = "data_beam_model_03c_selected_mesh.mat";

% Required mesh from full encounter support using 8 ppw.
omega_required_ref = freq.omega_response_max;
lambda_required = 2*pi*env.g/(omega_required_ref^2);
h_required = lambda_required/mesh_cfg.panels_per_wavelength;
nr_required = 30;
ntheta_required = ceil((2*pi*params.geometry.R)/h_required);
nx_required = ceil(params.geometry.L/h_required);
required_resolution_full_support = [nr_required ntheta_required nx_required];

% Required mesh from trusted mesh frequency (5 rad/s by default).
lambda_trusted = 2*pi*env.g/(freq.omega_mesh_ref^2);
h_trusted = lambda_trusted/mesh_cfg.panels_per_wavelength;
ntheta_required_trusted = ceil((2*pi*params.geometry.R)/h_trusted);
nx_required_trusted = ceil(params.geometry.L/h_trusted);
required_resolution_trusted_band = [nr_required ntheta_required_trusted nx_required_trusted];

mesh = struct();
mesh.capytaine = struct();
mesh.capytaine.cfg = mesh_cfg;
mesh.capytaine.resolution_convention = mesh_cfg.convention;
mesh.capytaine.required_omega_ref_full_support = omega_required_ref;
mesh.capytaine.required_lambda_full_support = lambda_required;
mesh.capytaine.required_panel_size_full_support = h_required;
mesh.capytaine.required_resolution_full_support = required_resolution_full_support;
mesh.capytaine.required_panel_count_full_support = (2*nr_required + nx_required) * ntheta_required;

mesh.capytaine.trusted_omega_ref = freq.omega_mesh_ref;
mesh.capytaine.required_lambda_trusted_band = lambda_trusted;
mesh.capytaine.required_panel_size_trusted_band = h_trusted;
mesh.capytaine.required_resolution_trusted_band = required_resolution_trusted_band;
mesh.capytaine.required_panel_count_trusted_band = (2*nr_required + nx_required_trusted) * ntheta_required_trusted;

mesh.capytaine.convergence_resolutions = mesh_cfg.convergence_resolutions;
mesh.capytaine.convergence_case_names = mesh_cfg.convergence_case_names;
mesh.capytaine.convergence_omega_grid = linspace(mesh_cfg.convergence_omega_min, mesh_cfg.convergence_omega_max, mesh_cfg.convergence_n_omega);
mesh.capytaine.convergence_mode_indices = mesh_cfg.convergence_mode_indices;
mesh.capytaine.convergence_mode_names = mesh_cfg.convergence_mode_names;

mesh.capytaine.active_resolution = mesh_cfg.active_resolution;
mesh.capytaine.active_case_name = mesh_cfg.active_case_name;
mesh.capytaine.resolution = mesh.capytaine.active_resolution; % backward-compatible alias for Script 03
mesh.capytaine.selected_by = "script_01_provisional_before_convergence";
mesh.capytaine.selection_reason = "Medium candidate selected provisionally; update with Script 03c after convergence study.";
mesh.capytaine.estimated_active_panel_count = (2*mesh.capytaine.active_resolution(1) + mesh.capytaine.active_resolution(3)) * mesh.capytaine.active_resolution(2);
mesh.capytaine.notes = [ ...
    "The 8-ppw required mesh for the full encounter support is stored but expected to be infeasible. " ...
    "Candidate practical meshes are provided for convergence checks. " ...
    "Script 03 uses active_resolution; Script 03b generates candidate meshes; Script 03c records final selection." ...
];

params.mesh = mesh;

%% Legacy encounter/sea wrappers
case_names = string({sea_cases.name});
active_idx = find(case_names == study.active_case_name, 1, 'first');
if isempty(active_idx), active_idx = 1; end
sea_state = sea_cases(active_idx);
sea_state.available_case_names = case_names(:);
sea_state.active_case_name = study.active_case_name;

encounter = struct();
encounter.U_list = study.U_list;
encounter.beta_deg = study.support_beta_deg;
encounter.beta_rad = deg2rad(study.support_beta_deg);
encounter.directional_beta_deg = study.directional_beta_deg;
encounter.directional_beta_rad = deg2rad(study.directional_beta_deg);
encounter.beta_mean_deg = study.beta_mean_deg;
encounter.spreading_s = study.spreading_s;
encounter.g = env.g;
encounter.depth = env.depth;
encounter.heading_convention = "omega_enc = omega_abs - (omega_abs^2/g)*U*cos(beta); beta=180 deg is head seas.";
encounter.omega_struct_min = freq.omega_response_min;
encounter.omega_struct_max = freq.omega_response_max;
encounter.omega_response_min = freq.omega_response_min;
encounter.omega_response_max = freq.omega_response_max;
encounter.freq = freq;

sea_state_library = struct();
sea_state_library.active_case_name = study.active_case_name;
sea_state_library.case_names = case_names(:);
sea_state_library.cases = sea_cases;
sea_state_library.study = study;

%% Legacy tf plus new grids
tf = struct();
tf.Nw_full = freq_cfg.Nw_full;
tf.omega_abs_full = sea_state.omega_abs_full;
tf.f_abs_full = sea_state.omega_abs_full/(2*pi);
tf.energy_cdf_abs_full = sea_state.energy_cdf_abs_full;
tf.idx_energy_band = sea_state.idx_energy_band;
tf.omega_abs = sea_state.omega_abs;
tf.f_abs = sea_state.f_abs;
tf.omega_min = sea_state.omega_min;
tf.omega_max = sea_state.omega_max;
tf.f_min = sea_state.f_min;
tf.f_max = sea_state.f_max;
tf.omega_wave_grid = freq.omega_wave_grid;
tf.omega_rad_solve_grid = freq.omega_rad_solve_grid;
tf.omega_response_grid = freq.omega_response_grid;
tf.freq_policy = freq;
tf.notes = "Legacy tf.omega_abs is the active sea case; use omega_*_grid for reusable Pipeline 1 artifacts.";

%% Print summary
fprintf('\nFrequency policy:\n');
fprintf('  wave/diffraction support: %.4f .. %.4f rad/s (%d pts)\n', freq.omega_wave_min, freq.omega_wave_max, numel(freq.omega_wave_grid));
fprintf('  encounter/radiation support: %.4f .. %.4f rad/s (%d pts, exponent %.3f)\n', ...
    freq.omega_response_min, freq.omega_response_max, numel(freq.omega_rad_solve_grid), freq.rad_grid_exponent);
fprintf('  mesh reference frequency: %.3f rad/s; fraction rad points below = %.3f\n', ...
    freq.omega_mesh_ref, freq.fraction_rad_points_below_mesh_ref);

fprintf('\nMesh policy:\n');
fprintf('  required full-support resolution = [%d %d %d], panels ≈ %.3g\n', ...
    mesh.capytaine.required_resolution_full_support(1), mesh.capytaine.required_resolution_full_support(2), mesh.capytaine.required_resolution_full_support(3), mesh.capytaine.required_panel_count_full_support);
fprintf('  required trusted-band resolution = [%d %d %d], panels ≈ %.3g\n', ...
    mesh.capytaine.required_resolution_trusted_band(1), mesh.capytaine.required_resolution_trusted_band(2), mesh.capytaine.required_resolution_trusted_band(3), mesh.capytaine.required_panel_count_trusted_band);
fprintf('  candidate resolutions:\n');
for i = 1:size(mesh.capytaine.convergence_resolutions,1)
    r = mesh.capytaine.convergence_resolutions(i,:);
    fprintf('    %-6s [%d %d %d]\n', mesh.capytaine.convergence_case_names(i), r(1), r(2), r(3));
end
fprintf('  active/provisional resolution = [%d %d %d]\n', mesh.capytaine.active_resolution);

fprintf('\nModal damping profile:\n');
fprintf('  zeta = [%s]\n', num2str(params.modal.zeta, ' %.3f'));

%% Save
save(out_params,  'params', '-v7');
save(out_tf,      'tf',     '-v7');
save(out_sea_enc, 'sea_state', 'sea_state_library', 'encounter', 'freq', 'study', '-v7');

fprintf('\nWrote:\n  %s\n  %s\n  %s\n', out_params, out_tf, out_sea_enc);

%% Local helpers
function k = local_wavenumber_deep(omega, g)
k = (omega.^2) ./ g;
end

function grid = local_powerlaw_grid(omega_min, omega_max, n, exponent)
if n <= 0
    grid = [];
    return;
end
if n == 1 || abs(omega_max - omega_min) < eps
    grid = omega_min;
    return;
end
x = linspace(0, 1, n);
y = x.^exponent;
grid = omega_min + (omega_max - omega_min).*y;
grid = unique(grid(:)).';
end

function y = local_clamp_scalar(x, lo, hi)
y = min(max(x, lo), hi);
end

function S = local_jonswap_omega(omega, Hs, Tp, gamma, g)
omega = omega(:);
omega_p = 2*pi/Tp;
omega = max(omega, 1e-12);
sigma = 0.09*ones(size(omega));
sigma(omega <= omega_p) = 0.07;
r = exp(-((omega./omega_p - 1).^2) ./ (2*sigma.^2));
shape = (g^2) .* (omega.^(-5)) .* exp(-(5/4)*(omega_p./omega).^4) .* (gamma.^r);
m0_target = (Hs/4)^2;
m0_shape  = trapz(omega, shape);
if ~(isfinite(m0_shape) && m0_shape > 0)
    error('JONSWAP shape integration failed.');
end
alpha = m0_target / m0_shape;
S = alpha * shape;
end
