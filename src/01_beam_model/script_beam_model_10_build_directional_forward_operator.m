% ==========================================================================
% Pipeline 1 — Step 11
%
% File:
%   script_beam_model_10_build_directional_forward_operator.m
%
% Purpose:
%   Build speed-specific directional hydroelastic forward-operator ingredients
%   needed by the next pipeline to compute measured responses.
%
%   This script does NOT compute final acceleration/strain responses and does
%   NOT apply any sea-state wave spectrum. Sea-state-specific forcing is stored
%   separately by Script 10 and should be combined with this operator later.
%
%   For each forward speed U and wave direction beta_j, this script maps the
%   absolute wave-frequency grid to the encounter-frequency grid,
%
%       omega_enc_abs_beta(omega_abs,beta_j,U)
%           = omega_abs - (omega_abs^2/g)*U*cos(beta_j),
%
%   interpolates the radiation coefficients Mh(omega), Ch(omega) onto the
%   encounter-frequency grid, and constructs the modal hydroelastic FRF
%
%       H_modal_abs_beta(omega_abs,beta_j,U)
%
%   which maps modal wave force to modal response:
%
%       q_modal = H_modal_abs_beta * F_modal.
%
%   The wave-force RAO G_beta_abs is also stored so that later scripts can
%   construct wave-amplitude-to-response operators:
%
%       q_modal = H_modal_abs_beta * G_beta_abs * A_wave.
%
% Run order:
%   01) script_beam_model_01_define_parameters.m
%   02) script_beam_model_02_build_fea_model.m
%   05) script_beam_model_05_hydrodynamics.py
%   07) script_beam_model_07_hydrostatics.py
%   09) script_beam_model_08_interpolate_and_synthesize_wave_force_raos.m
%   11) this script
%
% Inputs:
%   data/01_beam_model/data_beam_model_01_time_frequency_axis.mat
%   data/01_beam_model/data_beam_model_01_sea_state_and_encounter.mat
%   data/01_beam_model/data_beam_model_01_beam_parameters.mat
%   data/01_beam_model/data_beam_model_02_fea_model.mat
%   data/01_beam_model/data_beam_model_05_hydrodynamic_coefficients.mat
%   data/01_beam_model/data_beam_model_07_hydrostatic_stiffness.mat
%   data/01_beam_model/data_beam_model_08_wave_force_rao_directional.mat
%
% Outputs, one file per speed U:
%   data/01_beam_model/data_beam_model_10_forward_operator_U000_directional.mat
%   data/01_beam_model/data_beam_model_10_forward_operator_U005_directional.mat
%   data/01_beam_model/data_beam_model_10_forward_operator_U010_directional.mat
%
% Each output contains struct `forward` with key fields:
%   forward.U
%   forward.omega_abs                     [Nw x 1]
%   forward.beta_deg                      [Nbeta x 1]
%   forward.omega_enc_abs_beta                     [Nw x Nbeta]
%   forward.valid_enc_abs_beta                     [Nw x Nbeta]
%   forward.H_modal_abs_beta                   [Nw x Nbeta x Nm x Nm]
%   forward.G_beta_abs                    [Nw x Nbeta x Nm]
%   forward.Phi_disp                      full candidate displacement basis
%   forward.Phi_strain                    full candidate strain basis
%
% Notes:
%   - H_modal_abs_beta maps modal force to modal response.
%   - G_beta_abs maps wave amplitude to modal force.
%   - The next pipeline selects sensors and computes acceleration/strain
%     response operators using Phi_disp/Phi_strain and H_modal_abs_beta.
% ==========================================================================

clearvars; close all; clc;

fprintf('============================================================\n');
fprintf('SCRIPT 11: build directional forward-operator ingredients\n');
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

data_beam = fullfile(repo_root, 'data', '01_beam_model');

%% Add utility folders if present
utils_a = fullfile(repo_root, 'src', '01_beam_model', 'utils');
utils_b = fullfile(repo_root, 'src', '02_solve_forward_problem', 'utils');
added_paths = {};
if isfolder(utils_a), addpath(utils_a); added_paths{end+1} = utils_a; end %#ok<SAGROW>
if isfolder(utils_b), addpath(utils_b); added_paths{end+1} = utils_b; end %#ok<SAGROW>
cleanup_paths = onCleanup(@() local_cleanup_paths(added_paths));

%% Files
tf_mat     = fullfile(data_beam, 'data_beam_model_01_time_frequency_axis.mat');
sea_mat    = fullfile(data_beam, 'data_beam_model_01_sea_state_and_encounter.mat');
params_mat = fullfile(data_beam, 'data_beam_model_01_beam_parameters.mat');
fea_mat    = fullfile(data_beam, 'data_beam_model_02_fea_model.mat');
hyd_mat    = fullfile(data_beam, 'data_beam_model_05_hydrodynamic_coefficients.mat');
hs_mat     = fullfile(data_beam, 'data_beam_model_07_hydrostatic_stiffness.mat');
rao_mat    = fullfile(data_beam, 'data_beam_model_08_wave_force_rao_directional.mat');

local_assert_file(tf_mat);
local_assert_file(sea_mat);
local_assert_file(params_mat);
local_assert_file(fea_mat);
local_assert_file(hyd_mat);
local_assert_file(hs_mat);
local_assert_file(rao_mat);

%% Options
Nm_use = inf;                 % Use all modes available unless reduced below by available data.
interp_method = 'makima';

%% Load Script 01 axes and encounter definitions
S = load(tf_mat, 'tf');
tf = S.tf;

if isfield(tf, 'omega_wave_grid')
    omega_abs = tf.omega_wave_grid(:);
elseif isfield(tf, 'omega_abs')
    omega_abs = tf.omega_abs(:);
else
    error('Could not find tf.omega_wave_grid or tf.omega_abs in %s.', tf_mat);
end
f_abs = omega_abs/(2*pi);
Nw = numel(omega_abs);

S = load(sea_mat, 'encounter');
encounter = S.encounter;

if isfield(encounter, 'U_list')
    U_list = double(encounter.U_list(:).');
else
    error('encounter.U_list is required in %s', sea_mat);
end

if isfield(encounter, 'g')
    g = double(encounter.g);
else
    g = 9.81;
end

%% Load FEA modal model
S = load(fea_mat, 'fea');
fea = S.fea;

Mr = fea.modal.Mr(:);
Cr = fea.modal.Cr(:);
Kr = fea.modal.Kr(:);
Phi = fea.modal.Phi;

Nm_fea = numel(Mr);

%% Load hydrodynamic coefficients from Script 05
S = load(hyd_mat, 'hydrodynamic_coefficients');
if ~isfield(S, 'hydrodynamic_coefficients')
    error('Expected variable hydrodynamic_coefficients in %s.', hyd_mat);
end
hyd = S.hydrodynamic_coefficients;

omega_struct = local_get_first_field(hyd, {'omega', 'omega_struct', 'omega_rad_solve_grid'});
omega_struct = double(omega_struct(:));
if isempty(omega_struct), error('Hydrodynamic omega grid is empty.'); end
if ~issorted(omega_struct), error('Hydrodynamic omega grid must be sorted.'); end

Mh_struct = local_get_first_field(hyd, {'added_mass', 'Mh_struct'});
Ch_struct = local_get_first_field(hyd, {'radiation_damping', 'Ch_struct'});
[Mh_struct, Ch_struct] = local_normalize_hydro_to_NwNmNm(Mh_struct, Ch_struct, numel(omega_struct));

mode_indices_hyd = local_optional_field(hyd, 'mode_indices', []);
mode_names_hyd = local_optional_field(hyd, 'mode_names', []);

Nm_hyd = size(Mh_struct, 2);

%% Load hydrostatic stiffness from Script 07
S = load(hs_mat, 'hydrostatic_stiffness');
if ~isfield(S, 'hydrostatic_stiffness')
    error('Expected variable hydrostatic_stiffness in %s.', hs_mat);
end
hs = S.hydrostatic_stiffness;

Kh = local_get_first_field(hs, {'stiffness', 'Kh', 'hydrostatic_stiffness'});
Kh = double(Kh);

mode_indices_hs = local_optional_field(hs, 'mode_indices', []);
mode_names_hs = local_optional_field(hs, 'mode_names', []);

if ~isempty(mode_indices_hyd) && ~isempty(mode_indices_hs)
    if ~isequal(double(mode_indices_hyd(:)), double(mode_indices_hs(:)))
        error('Mode indices differ between Script 05 and Script 07 outputs.');
    end
end

Nm_hs = min(size(Kh, 1), size(Kh, 2));

%% Load directional wave-force RAOs from Script 09
S = load(rao_mat, 'wave_force_rao_directional');
if ~isfield(S, 'wave_force_rao_directional')
    error('Expected variable wave_force_rao_directional in %s.', rao_mat);
end
rao = S.wave_force_rao_directional;

omega_rao = double(rao.omega_abs(:));
if numel(omega_rao) ~= Nw || max(abs(omega_rao - omega_abs)) > 1e-10
    error('Script 09 omega_abs grid does not match Script 01 wave grid. Rerun Script 09.');
end

beta_deg = double(rao.beta_deg(:));
if isfield(rao, 'beta_rad')
    beta_rad = double(rao.beta_rad(:));
else
    beta_rad = deg2rad(beta_deg);
end
Nbeta = numel(beta_deg);

G_beta_abs = rao.G_beta_abs;
if size(G_beta_abs, 1) ~= Nw || size(G_beta_abs, 2) ~= Nbeta
    error('G_beta_abs must have size [Nw x Nbeta x Nm]. Got %s.', mat2str(size(G_beta_abs)));
end
Nm_rao = size(G_beta_abs, 3);

mode_indices_rao = local_optional_field(rao, 'mode_indices', []);
mode_names_rao = local_optional_field(rao, 'mode_names', []);

%% Decide final modal dimension and truncate consistently
Nm = min([Nm_use, Nm_fea, Nm_hyd, Nm_hs, Nm_rao]);
if ~isfinite(Nm) || Nm < 1
    error('Could not determine a valid number of modes.');
end
Nm = double(Nm);

Mr = Mr(1:Nm);
Cr = Cr(1:Nm);
Kr = Kr(1:Nm);
Phi = Phi(:, 1:Nm);
Mr_mat = diag(Mr);
Kr_mat = diag(Kr);

Mh_struct = Mh_struct(:, 1:Nm, 1:Nm);
Ch_struct = Ch_struct(:, 1:Nm, 1:Nm);
Kh = Kh(1:Nm, 1:Nm);
G_beta_abs = G_beta_abs(:, :, 1:Nm);

mode_indices = local_select_mode_indices(mode_indices_hyd, mode_indices_hs, mode_indices_rao, Nm);
mode_names = local_select_mode_names(mode_names_hyd, mode_names_hs, mode_names_rao, Nm);

fprintf('Using Nm = %d modes.\n', Nm);
fprintf('Hydro grid: [%.6f, %.6f] rad/s, N=%d\n', min(omega_struct), max(omega_struct), numel(omega_struct));
fprintf('Wave/RAO grid: [%.6f, %.6f] rad/s, N=%d\n', min(omega_abs), max(omega_abs), Nw);
fprintf('Directions: %d beta lines.\n', Nbeta);

%% Build full candidate measurement bases, but do not select sensors here
S = load(params_mat, 'params');
params = S.params;

R = params.geometry.R;
Ne = params.Ne;
xn = params.xn(:);
Nd = 2*(Ne+1);

if size(Phi, 1) ~= Nd
    error('Phi row count (%d) does not match expected structural DOFs Nd=%d.', size(Phi, 1), Nd);
end

% Displacement measurement basis: nodal vertical displacements.
Ndisp = Ne + 1;
disp_dofs = 1:2:Nd;
P = eye(Nd);
P = P(disp_dofs, :);
Phi_disp = P * Phi;                 % [Ndisp x Nm]

% Strain measurement basis: element midpoint bending strain.
B_strain = zeros(Ne, Nd);
for e = 1:Ne
    idx = 2*(e-1) + (1:4);
    Le = xn(e+1) - xn(e);
    B_elem = fcn_beam_element_B_bending_strain(Le, 0, R);
    B_strain(e, idx) = B_elem;
end
Phi_strain = B_strain * Phi;         % [Ne x Nm]

% Match prior convention: rigid-body modes carry no bending strain.
if Nm >= 2
    Phi_strain(:, 1) = 0;
    Phi_strain(:, 2) = 0;
end

x_elem = 0.5*(xn(1:end-1) + xn(2:end));
Ny_full = Ndisp + Ne;

fprintf('Candidate measurement bases: Ndisp=%d, Ne=%d, Ny_full=%d\n', Ndisp, Ne, Ny_full);

%% Absolute-grid wavenumber
k_abs = omega_abs.^2 / g;

%% Build and save one directional forward-operator ingredient file per speed
for iU = 1:numel(U_list)
    U = U_list(iU);

    fprintf('\n------------------------------------------------------------\n');
    fprintf('Building forward-operator ingredients for U = %.3f m/s\n', U);
    fprintf('------------------------------------------------------------\n');

    omega_enc_abs_beta = zeros(Nw, Nbeta);
    valid_enc_abs_beta = false(Nw, Nbeta);
    H_modal_abs_beta = complex(zeros(Nw, Nbeta, Nm, Nm), 0.0);

    for jb = 1:Nbeta
        beta = beta_rad(jb);
        omega_e = omega_abs - k_abs .* U .* cos(beta);
        omega_enc_abs_beta(:, jb) = omega_e;

        valid = isfinite(omega_e) & ...
                (omega_e >= omega_struct(1)) & ...
                (omega_e <= omega_struct(end));
        valid_enc_abs_beta(:, jb) = valid;

        if ~any(valid)
            warning('No valid encounter frequencies for U=%.3f, beta=%.3f deg.', U, beta_deg(jb));
            continue;
        end

        Mh_enc = zeros(Nw, Nm, Nm);
        Ch_enc = zeros(Nw, Nm, Nm);

        for a = 1:Nm
            for b = 1:Nm
                yM = squeeze(Mh_struct(:, a, b));
                yC = squeeze(Ch_struct(:, a, b));

                Mh_enc(valid, a, b) = interp1(omega_struct, yM, omega_e(valid), interp_method);
                Ch_enc(valid, a, b) = interp1(omega_struct, yC, omega_e(valid), interp_method);
            end
        end

        % Invalid entries remain zero and are flagged by valid_enc_abs_beta.
        FRF_modal_j = fcn_compute_frf_modal( ...
            'FrequencyAxis',        omega_e/(2*pi), ...
            'ModalMass',            Mr_mat, ...
            'ModalDamping',         Cr, ...
            'ModalStiffness',       Kr_mat, ...
            'AddedMass',            Mh_enc, ...
            'RadiationDamping',     Ch_enc, ...
            'HydrostaticStiffness', Kh);

        if size(FRF_modal_j, 1) ~= Nw || size(FRF_modal_j, 2) < Nm || size(FRF_modal_j, 3) < Nm
            error('Unexpected FRF_modal size for beta %.3f deg: %s', beta_deg(jb), mat2str(size(FRF_modal_j)));
        end

        H_modal_abs_beta(:, jb, :, :) = FRF_modal_j(:, 1:Nm, 1:Nm);

        fprintf('  beta %7.2f deg: valid %d/%d, omega_e=[%.4f, %.4f]\n', ...
            beta_deg(jb), nnz(valid), Nw, min(omega_e), max(omega_e));
    end

    forward = struct();
    forward.U = U;
    forward.g = g;

    forward.omega_abs = omega_abs;
    forward.f_abs = f_abs;
    forward.beta_deg = beta_deg;
    forward.beta_rad = beta_rad;
    forward.omega_enc_abs_beta = omega_enc_abs_beta;
    forward.f_enc = omega_enc_abs_beta/(2*pi);
    forward.valid_enc_abs_beta = valid_enc_abs_beta;

    forward.omega_struct = omega_struct;
    forward.mode_indices = mode_indices;
    forward.mode_names = mode_names;

    % Key forward-operator ingredients.
    forward.H_modal_abs_beta = H_modal_abs_beta;      % [Nw x Nbeta x Nm x Nm], modal force -> modal response
    forward.G_beta_abs = G_beta_abs;        % [Nw x Nbeta x Nm], wave amplitude -> modal force

    % Dynamic ingredients retained for traceability/debugging.
    forward.Mr = Mr;
    forward.Cr = Cr;
    forward.Kr = Kr;
    forward.Kh = Kh;
    forward.Nm = Nm;
    forward.Nbeta = Nbeta;
    forward.Nw = Nw;

    % Candidate observation bases retained for downstream sensor selection.
    forward.Phi_disp = Phi_disp;
    forward.Phi_strain = Phi_strain;
    forward.xn = xn;
    forward.x_elem = x_elem;
    forward.Ndisp = Ndisp;
    forward.Ne = Ne;
    forward.Ny_full = Ny_full;

    forward.meta = struct();
    forward.meta.description = [ ...
        "Directional hydroelastic forward-operator ingredients. ", ...
        "This file does not apply a sea-state spectrum and does not select sensors." ...
    ];
    forward.meta.H_modal_definition = ...
        "H_modal_abs_beta maps modal excitation force to modal displacement response at encounter frequency.";
    forward.meta.G_beta_definition = ...
        "G_beta_abs maps incident wave amplitude at absolute frequency and direction to modal excitation force.";
    forward.meta.encounter_formula = ...
        "omega_enc_abs_beta = omega_abs - omega_abs^2/g * U * cos(beta).";
    forward.meta.hydro_file = hyd_mat;
    forward.meta.hydrostatic_file = hs_mat;
    forward.meta.rao_file = rao_mat;
    forward.meta.fea_file = fea_mat;
    forward.meta.params_file = params_mat;
    forward.meta.tf_file = tf_mat;
    forward.meta.sea_encounter_file = sea_mat;
    forward.meta.interp_method = interp_method;

    out_mat = fullfile(data_beam, sprintf('data_beam_model_10_forward_operator_U%03.0f_directional.mat', U));
    if isfile(out_mat), delete(out_mat); end
    save(out_mat, 'forward', '-v7.3');

    fprintf('Saved directional forward-operator ingredients:\n  %s\n', out_mat);
    fprintf('  H_modal_abs_beta size: %s\n', mat2str(size(H_modal_abs_beta)));
    fprintf('  G_beta_abs size:  %s\n', mat2str(size(G_beta_abs)));
end

fprintf('\nSCRIPT 11 complete.\n');

%% Local helpers
function local_assert_file(p)
    if ~isfile(p)
        error('Missing required file: %s', p);
    end
end

function local_cleanup_paths(paths)
    for i = 1:numel(paths)
        if isfolder(paths{i})
            rmpath(paths{i});
        end
    end
end

function value = local_get_first_field(S, names)
    for i = 1:numel(names)
        if isfield(S, names{i})
            value = S.(names{i});
            return;
        end
    end
    error('None of the expected fields were found: %s', strjoin(names, ', '));
end

function value = local_optional_field(S, name, default_value)
    if isfield(S, name)
        value = S.(name);
    else
        value = default_value;
    end
end

function [Mh, Ch] = local_normalize_hydro_to_NwNmNm(Mh_raw, Ch_raw, Nw)
% Accepts common layouts:
%   [Nw x Nm x Nm]
%   [Nm x Nm x Nw]
% Returns:
%   [Nw x Nm x Nm]

    Mh = double(Mh_raw);
    Ch = double(Ch_raw);

    if ndims(Mh) ~= 3 || ndims(Ch) ~= 3
        error('Mh and Ch must be 3D. Mh=%s Ch=%s', mat2str(size(Mh)), mat2str(size(Ch)));
    end
    if ~isequal(size(Mh), size(Ch))
        error('Mh and Ch size mismatch: Mh=%s Ch=%s', mat2str(size(Mh)), mat2str(size(Ch)));
    end

    sz = size(Mh);
    if sz(1) == Nw
        return;
    elseif sz(3) == Nw
        Mh = permute(Mh, [3 1 2]);
        Ch = permute(Ch, [3 1 2]);
    else
        error('Unrecognized Mh/Ch layout. size=%s, Nw=%d', mat2str(sz), Nw);
    end
end

function mode_indices = local_select_mode_indices(a, b, c, Nm)
    candidates = {a, b, c};
    mode_indices = [];
    for i = 1:numel(candidates)
        x = candidates{i};
        if ~isempty(x) && numel(x) >= Nm
            mode_indices = double(x(:));
            mode_indices = mode_indices(1:Nm);
            return;
        end
    end
    mode_indices = (1:Nm).';
end

function mode_names = local_select_mode_names(a, b, c, Nm)
    candidates = {a, b, c};
    for i = 1:numel(candidates)
        x = candidates{i};
        if ~isempty(x) && numel(x) >= Nm
            mode_names = cellstr(string(x(:)));
            mode_names = mode_names(1:Nm);
            mode_names = string(mode_names(:));
            return;
        end
    end
    mode_names = strings(Nm, 1);
    for i = 1:Nm
        mode_names(i) = sprintf('mode%02d', i);
    end
end
