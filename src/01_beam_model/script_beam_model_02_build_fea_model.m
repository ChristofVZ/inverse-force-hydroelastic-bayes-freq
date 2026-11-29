% ==========================================================================
% Pipeline A: Hydroelastic model generation pipeline
%
% See the LICENSE file in the root repository for full license terms.
%
% File:     script_beam_model_02_build_fea_model.m
% Purpose:  Build the structural (dry) beam FE model using parameters saved
%           by script 01, then export FE matrices and modal data as MAT.
%
% Run order:
%   01) script_beam_model_01_define_parameters.m
%   02) This script (MATLAB) writes:
%       - data_beam_model_02_fea_model.mat
%
% Inputs (MAT):
%   - /data/01_beam_model/data_beam_model_01_beam_parameters.mat
%
% Outputs (MAT):
%   - /data/01_beam_model/data_beam_model_02_fea_model.mat
%
% Requirements:
%   - Base MATLAB only (no toolboxes).
%   - Uses user-defined functions:
%       src/beam_model/utils/fcn_beam_fe_assemble_mk.m
%       src/beam_model/utils/fcn_beam_modal_analysis.m
% ==========================================================================

%% Housekeeping
clearvars; close all; clc;

%% Locate repository root (robust, no external helpers)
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

% Add beam_model utilities (NO genpath; explicit and reproducible)
bm_utils = fullfile(repo_root, 'src', '01_beam_model', 'utils');
if isfolder(bm_utils)
    addpath(bm_utils);
else
    error('Beam model utils directory not found: %s', bm_utils);
end

%% Inputs / Outputs
in_params = fullfile(data_beam, 'data_beam_model_01_beam_parameters.mat');
out_fea   = fullfile(data_beam, 'data_beam_model_02_fea_model.mat');

S = load(in_params, 'params');
params = S.params;

%% Unpack parameters
Ne = params.Ne;
xn = params.xn;

E   = params.material.E;
rho = params.material.rho;
nu  = params.material.nu;

A = params.section.A;
I = params.section.I;

bc        = params.bc;
beam_type = params.beam_type;

max_num_modes = params.modal.max_num_modes;
if isfield(params.modal, 'zeta')
    zeta_modal = params.modal.zeta;
else
    zeta_modal = params.modal.zeta_const;
end

%% Assemble FE mass/stiffness matrices (user function)
[M, K, active_dofs] = fcn_beam_fe_assemble_mk( ...
    'NodeCoordinates',    xn, ...
    'ElasticModulus',     E, ...
    'Density',            rho, ...
    'PoissonRatio',       nu, ...
    'Area',               A, ...
    'MomentOfInertia',    I, ...
    'BoundaryConditions', bc, ...
    'BeamType',           beam_type);

ndof = size(K, 1);

% Vertical DOFs in the full (unconstrained) indexing scheme
udof_full = 1:2:2*(Ne+1);
[udof_active, ~, udof_active_loc] = intersect(udof_full, active_dofs);

%% Modal analysis + damping + truncation (user function)
modal = fcn_beam_modal_analysis(M, K, max_num_modes, zeta_modal);

%% Pack output struct
fea = struct();
fea.bc           = bc;
fea.beam_type    = beam_type;
fea.Ne           = Ne;
fea.num_nodes    = Ne + 1;

fea.xn           = xn;
fea.ndof         = ndof;

fea.active_dofs              = active_dofs;
fea.vertical_dofs_full       = udof_full;
fea.vertical_dofs_active     = udof_active;
fea.vertical_dofs_active_loc = udof_active_loc;

fea.M = M;
fea.C = modal.C;
fea.K = K;

fea.modal = modal;

%% Save (v7.3 because matrices can be large)
save(out_fea, 'fea', '-v7.3');
fprintf('Wrote: %s\n', out_fea);

