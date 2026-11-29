% =========================================================================
% Pipeline 1 — Step 03c
%
% File:
%   script_beam_model_03c_select_production_mesh.m
%
% Purpose:
%   Record the selected production mesh after reviewing the convergence
%   study. This script does NOT modify Script 01 outputs.
%
% Output:
%   data/01_beam_model/data_beam_model_03c_selected_mesh.mat
%
% The selected mesh is used by:
%
%   Script 04a:
%       - generate the production Capytaine mesh
%       - interpolate dry structural modes onto the fluid mesh
%
%   Script 04b:
%       - generate diagnostic plots of the production mesh and fluid modes
%
%   Script 05:
%       - compute production hydrodynamic coefficients
% =========================================================================

clearvars; close all; clc;

fprintf('============================================================\n');
fprintf('SCRIPT 03c: select production mesh\n');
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

    if isfile(fullfile(repo_root,'.project-root.txt'))
        break
    end

    parent = fileparts(repo_root);

    if strcmp(parent,repo_root)
        error('Could not locate repository root.');
    end

    repo_root = parent;

end

%% Output location

data_beam = fullfile(repo_root,'data','01_beam_model');

if ~isfolder(data_beam)
    mkdir(data_beam);
end

outfile = fullfile( ...
    data_beam, ...
    'data_beam_model_03c_selected_mesh.mat');

%% ------------------------------------------------------------------------
% USER SELECTION
% -------------------------------------------------------------------------

selected = struct();

% Selected Capytaine resolution [nr ntheta nx]
selected.resolution = [30 50 500];

% Whether the production solve should include a lid
selected.with_lid = true;

% Optional descriptive name
selected.case_name = "fine";

% Notes
selected.reason = ...
    "Selected after inspection of Script 03a/03b convergence results.";

selected.selected_by = ...
    "script_beam_model_03c_select_production_mesh";

selected.timestamp = string(datetime('now'));

%% Save

save(outfile,'selected','-v7');

fprintf('\nSelected production mesh\n');
fprintf('------------------------------------------------------------\n');
fprintf('Resolution : [%d %d %d]\n',selected.resolution);
fprintf('With lid   : %d\n',selected.with_lid);
fprintf('Case name  : %s\n',selected.case_name);

fprintf('\nWrote:\n  %s\n',outfile);