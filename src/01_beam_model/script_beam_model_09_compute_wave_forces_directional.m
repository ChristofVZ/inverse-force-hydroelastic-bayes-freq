% ==========================================================================
% Pipeline 1 — Step 10
%
% File:
%   script_beam_model_09_compute_wave_forces_directional.m
%
% Purpose:
%   Convert directional modal wave-force RAOs from Script 09 into modal wave-
%   force amplitude inputs for every sea state defined by Script 01.
%
% Physical role in the pipeline:
%   Script 09 gives the vessel loading kernel
%
%       G_beta_abs(omega_abs, beta, mode)
%
%   in units of modal force per unit wave amplitude. Script 10 applies the
%   sea-state wave spectrum and directional spreading to construct
%
%       F_exc_beta(omega_abs, beta, mode)
%
%   for each sea case. Forward speed is NOT used here; speed enters later
%   through encounter-frequency mapping in the forward-operator script.
%
% Run order:
%   01) script_beam_model_01_define_parameters.m
%   08) script_beam_model_08_interpolate_and_synthesize_wave_force_raos.m
%   09) this script
%
% Inputs:
%   data/01_beam_model/data_beam_model_08_wave_force_rao_directional.mat
%       wave_force_rao_directional.G_beta_abs
%       wave_force_rao_directional.omega_abs
%       wave_force_rao_directional.beta_deg
%
%   data/01_beam_model/data_beam_model_01_sea_state_and_encounter.mat
%       sea_state_library.cases(ic).omega_abs
%       sea_state_library.cases(ic).S_eta_abs
%       study.Hs, study.Tp_list, encounter.beta_mean_deg, encounter.spreading_s
%
% Output:
%   data/01_beam_model/data_beam_model_09_wave_forces_directional.mat
%
% Saved MATLAB variable:
%   wave_forces_directional
%
% Main fields:
%   wave_forces_directional.omega_abs                 (Nw x 1)
%   wave_forces_directional.beta_deg                  (Nbeta x 1)
%   wave_forces_directional.mode_names                (Nm x 1 string)
%   wave_forces_directional.directional_spreading     (Nbeta x 1), normalized over beta [rad]
%   wave_forces_directional.cases(ic).S_eta           (Nw x 1)
%   wave_forces_directional.cases(ic).A_wave          (Nw x 1)
%   wave_forces_directional.cases(ic).A_wave_beta     (Nw x Nbeta)
%   wave_forces_directional.cases(ic).F_exc_beta      (Nw x Nbeta x Nm)
%
% Matrix order:
%   F_exc_beta(k,j,m) means:
%       k = absolute wave-frequency index,
%       j = wave-direction index,
%       m = modal DOF index.
% ========================================================================== 

clearvars; close all; clc;

fprintf('============================================================\n');
fprintf('SCRIPT 10: compute directional modal wave forces\n');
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

%% Files

rao_mat = fullfile(data_beam, 'data_beam_model_08_wave_force_rao_directional.mat');
sea_mat = fullfile(data_beam, 'data_beam_model_01_sea_state_and_encounter.mat');
out_mat = fullfile(data_beam, 'data_beam_model_09_wave_forces_directional.mat');

local_assert_file(rao_mat);
local_assert_file(sea_mat);

%% Options

% If true, directional spreading is applied to the wave-amplitude bins, so the
% total directional variance integrates back to the 1D wave spectrum.
apply_directional_spreading = true;

% If true, output amplitudes are deterministic positive spectral-bin amplitudes
% with zero phase. Random/realization phases should be added later, not here.
zero_phase_amplitudes = true;

%% Load directional RAOs from Script 09

S = load(rao_mat, 'wave_force_rao_directional');
if ~isfield(S, 'wave_force_rao_directional')
    error('Missing variable wave_force_rao_directional in %s.', rao_mat);
end

rao = S.wave_force_rao_directional;
required_rao_fields = {'omega_abs', 'f_abs', 'beta_deg', 'beta_rad', 'G_beta_abs'};
for i = 1:numel(required_rao_fields)
    if ~isfield(rao, required_rao_fields{i})
        error('wave_force_rao_directional is missing required field: %s', required_rao_fields{i});
    end
end

omega_abs = double(rao.omega_abs(:));
f_abs = double(rao.f_abs(:));
beta_deg = double(rao.beta_deg(:));
beta_rad = double(rao.beta_rad(:));
G_beta_abs = complex(rao.G_beta_abs);

[Nw, Nbeta, Nm] = size(G_beta_abs);

if numel(omega_abs) ~= Nw
    error('omega_abs length (%d) does not match G_beta_abs size (%d).', numel(omega_abs), Nw);
end
if numel(beta_deg) ~= Nbeta
    error('beta_deg length (%d) does not match G_beta_abs size (%d).', numel(beta_deg), Nbeta);
end
if ~issorted(omega_abs)
    error('omega_abs must be sorted ascending.');
end

mode_names = local_get_field_or_default_string(rao, 'mode_names', Nm);
mode_indices = local_get_field_or_default_indices(rao, 'mode_indices', Nm);

%% Load sea-state library from Script 01

S = load(sea_mat, 'sea_state', 'sea_state_library', 'study', 'encounter');
if ~isfield(S, 'sea_state_library')
    error('Missing variable sea_state_library in %s.', sea_mat);
end

sea_state_library = S.sea_state_library;
sea_cases = sea_state_library.cases;
Ncases = numel(sea_cases);

if Ncases < 1
    error('sea_state_library.cases is empty.');
end

case_names = string({sea_cases.name}).';

if isfield(S, 'sea_state') && isfield(S.sea_state, 'active_case_name')
    active_case_name = string(S.sea_state.active_case_name);
elseif isfield(sea_state_library, 'active_case_name')
    active_case_name = string(sea_state_library.active_case_name);
else
    active_case_name = case_names(1);
end

active_idx = find(case_names == active_case_name, 1, 'first');
if isempty(active_idx)
    active_idx = 1;
    active_case_name = case_names(1);
end

%% Directional spreading over beta grid

if isfield(S, 'encounter') && isfield(S.encounter, 'beta_mean_deg')
    beta_mean_deg = double(S.encounter.beta_mean_deg);
    beta_mean_deg = beta_mean_deg(1);
elseif isfield(S, 'study') && isfield(S.study, 'beta_mean_deg')
    beta_mean_deg = double(S.study.beta_mean_deg);
    beta_mean_deg = beta_mean_deg(1);
else
    beta_mean_deg = 180.0;
end

if isfield(S, 'encounter') && isfield(S.encounter, 'spreading_s')
    spreading_s = double(S.encounter.spreading_s);
    spreading_s = spreading_s(1);
elseif isfield(S, 'study') && isfield(S.study, 'spreading_s')
    spreading_s = double(S.study.spreading_s);
    spreading_s = spreading_s(1);
else
    spreading_s = 0.0;
end

D_beta = local_cos2s_spreading(beta_rad, deg2rad(beta_mean_deg), spreading_s);
dbeta = local_grid_spacing(beta_rad);

% Normalize the discrete integral sum_j D_j * dbeta_j = 1.
D_integral = sum(D_beta(:) .* dbeta(:));
if ~(isfinite(D_integral) && D_integral > 0)
    error('Directional spreading normalization failed.');
end
D_beta = D_beta ./ D_integral;
D_integral = sum(D_beta(:) .* dbeta(:));

%% Frequency bin widths for spectral amplitudes

domega = local_grid_spacing(omega_abs);

%% Compute wave spectra and modal forces

cases = repmat(struct(), Ncases, 1);

for ic = 1:Ncases
    sea = sea_cases(ic);
    name = string(sea.name);

    [S_eta, spectrum_source] = local_interpolate_sea_spectrum(sea, omega_abs);

    % 1D deterministic positive wave-amplitude bins. These amplitudes satisfy
    % approximately sum(0.5*A_wave.^2) = integral S_eta d_omega.
    A_wave = sqrt(max(0.0, 2.0 .* S_eta(:) .* domega(:)));

    if apply_directional_spreading
        A_wave_beta = zeros(Nw, Nbeta);
        for jb = 1:Nbeta
            A_wave_beta(:,jb) = sqrt(max(0.0, 2.0 .* S_eta(:) .* domega(:) .* D_beta(jb) .* dbeta(jb)));
        end
    else
        A_wave_beta = repmat(A_wave(:), 1, Nbeta);
    end

    if zero_phase_amplitudes
        A_wave = complex(A_wave, 0.0);
        A_wave_beta = complex(A_wave_beta, 0.0);
    end

    F_exc_beta = complex(zeros(Nw, Nbeta, Nm), 0.0);
    for jb = 1:Nbeta
        for m = 1:Nm
            F_exc_beta(:,jb,m) = G_beta_abs(:,jb,m) .* A_wave_beta(:,jb);
        end
    end

    cases(ic).name = name;
    cases(ic).omega_abs = omega_abs;
    cases(ic).f_abs = f_abs;
    cases(ic).beta_deg = beta_deg;
    cases(ic).beta_rad = beta_rad;
    cases(ic).S_eta = S_eta(:);
    cases(ic).spectrum_source = spectrum_source;
    cases(ic).A_wave = A_wave(:);
    cases(ic).A_wave_beta = A_wave_beta;
    cases(ic).F_exc_beta = F_exc_beta;
    cases(ic).matrix_order = "F_exc_beta: omega_abs, beta, mode";

    if isfield(sea, 'Hs'), cases(ic).Hs = double(sea.Hs); end
    if isfield(sea, 'Tp'), cases(ic).Tp = double(sea.Tp); end
    if isfield(sea, 'gamma'), cases(ic).gamma = double(sea.gamma); end
    if isfield(sea, 'model'), cases(ic).model = string(sea.model); end

    fprintf('  Case %-8s: spectrum source=%s, max S_eta=%.6e, max |F|=%.6e\n', ...
        name, spectrum_source, max(S_eta), max(abs(F_exc_beta(:))));
end

%% Pack output struct

wave_forces_directional = struct();
wave_forces_directional.description = ...
    "Directional modal wave-force amplitudes generated from Script 09 RAOs and Script 01 sea states.";
wave_forces_directional.omega_abs = omega_abs;
wave_forces_directional.f_abs = f_abs;
wave_forces_directional.beta_deg = beta_deg;
wave_forces_directional.beta_rad = beta_rad;
wave_forces_directional.mode_names = mode_names;
wave_forces_directional.mode_indices = mode_indices;
wave_forces_directional.Nw = Nw;
wave_forces_directional.Nbeta = Nbeta;
wave_forces_directional.Nm = Nm;
wave_forces_directional.case_names = case_names;
wave_forces_directional.active_case_name = active_case_name;
wave_forces_directional.active_case_index = active_idx;
wave_forces_directional.cases = cases;
wave_forces_directional.directional_spreading = D_beta(:);
wave_forces_directional.directional_bin_width_rad = dbeta(:);
wave_forces_directional.directional_spreading_integral = D_integral;
wave_forces_directional.beta_mean_deg = beta_mean_deg;
wave_forces_directional.spreading_s = spreading_s;
wave_forces_directional.apply_directional_spreading = apply_directional_spreading;
wave_forces_directional.zero_phase_amplitudes = zero_phase_amplitudes;
wave_forces_directional.matrix_order = "F_exc_beta: omega_abs, beta, mode";
wave_forces_directional.force_definition = ...
    "F_exc_beta = G_beta_abs .* A_wave_beta; A_wave_beta includes spectral bin width and directional spreading.";
wave_forces_directional.source_wave_force_rao_directional_mat = rao_mat;
wave_forces_directional.source_sea_enc_mat = sea_mat;
wave_forces_directional.source_script = "script_beam_model_10_compute_wave_forces_directional.m";
wave_forces_directional.notes = [ ...
    "Script 10 is sea-state dependent but speed independent. ", ...
    "Forward speed enters later through encounter-frequency forward operators. ", ...
    "A_wave and A_wave_beta are deterministic zero-phase spectral-bin amplitudes; stochastic phases may be applied later." ...
];

% Convenience active-case fields for interactive inspection only. Downstream
% scripts should prefer wave_forces_directional.cases(ic).
wave_forces_directional.active.A_wave = cases(active_idx).A_wave;
wave_forces_directional.active.A_wave_beta = cases(active_idx).A_wave_beta;
wave_forces_directional.active.F_exc_beta = cases(active_idx).F_exc_beta;

%% Save

if isfile(out_mat)
    delete(out_mat);
end
save(out_mat, 'wave_forces_directional', '-v7.3');

fprintf('\nWrote:\n  %s\n', out_mat);
fprintf('  Sea cases: %d\n', Ncases);
fprintf('  Omega grid: N=%d, [%.6f, %.6f] rad/s\n', Nw, min(omega_abs), max(omega_abs));
fprintf('  Beta grid:  N=%d, [%.3f, %.3f] deg\n', Nbeta, min(beta_deg), max(beta_deg));
fprintf('  Modes:      %d\n', Nm);
fprintf('  Active case: %s\n', active_case_name);
fprintf('Done.\n');

%% Local helpers

function local_assert_file(p)
    if ~isfile(p)
        error('Missing required file: %s', p);
    end
end

function names = local_get_field_or_default_string(S, field_name, N)
    if isfield(S, field_name)
        try
            names = string(S.(field_name)(:));
        catch
            names = strings(0,1);
        end
    else
        names = strings(0,1);
    end

    if numel(names) ~= N
        names = strings(N,1);
        for i = 1:N
            names(i) = sprintf('mode%02d', i);
        end
    end
end

function idx = local_get_field_or_default_indices(S, field_name, N)
    if isfield(S, field_name)
        idx = double(S.(field_name)(:));
    else
        idx = (1:N).';
    end

    if numel(idx) ~= N
        idx = (1:N).';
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
    edges(2:n) = 0.5 .* (x(1:end-1) + x(2:end));
    edges(1) = x(1) - 0.5 .* (x(2) - x(1));
    edges(end) = x(end) + 0.5 .* (x(end) - x(end-1));
    d = diff(edges);
end

function D = local_cos2s_spreading(beta_rad, beta_mean_rad, s)
    beta_rad = double(beta_rad(:));
    s = max(0.0, double(s));

    if s == 0
        D = ones(size(beta_rad));
        return;
    end

    % Wrap angular difference to [-pi, pi]. Cosine spreading is nonzero only
    % within +/- 90 degrees of the mean direction.
    theta = atan2(sin(beta_rad - beta_mean_rad), cos(beta_rad - beta_mean_rad));
    c = cos(0.5 .* theta);
    c = max(c, 0.0);
    D = c .^ (2*s);
end

function [S_eta, source_label] = local_interpolate_sea_spectrum(sea, omega_tgt)
    omega_tgt = double(omega_tgt(:));

    if isfield(sea, 'omega_abs') && isfield(sea, 'S_eta_abs')
        omega_src = double(sea.omega_abs(:));
        S_src = double(sea.S_eta_abs(:));
        source_label = "sea.S_eta_abs";
    elseif isfield(sea, 'omega_abs_full') && isfield(sea, 'S_eta_abs_full')
        omega_src = double(sea.omega_abs_full(:));
        S_src = double(sea.S_eta_abs_full(:));
        source_label = "sea.S_eta_abs_full";
    else
        error('Sea case %s does not contain S_eta_abs or S_eta_abs_full.', string(sea.name));
    end

    if numel(omega_src) ~= numel(S_src)
        error('Sea case %s omega/S_eta size mismatch.', string(sea.name));
    end
    if any(~isfinite(omega_src)) || any(~isfinite(S_src))
        error('Sea case %s contains non-finite spectrum values.', string(sea.name));
    end
    if any(diff(omega_src) <= 0)
        [omega_src, order] = sort(omega_src);
        S_src = S_src(order);
    end

    S_eta = interp1(omega_src, S_src, omega_tgt, 'pchip', 0.0);
    S_eta = max(double(S_eta(:)), 0.0);
end
