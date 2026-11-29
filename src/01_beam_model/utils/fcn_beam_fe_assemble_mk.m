function [M, K, active_dofs] = fcn_beam_fe_assemble_mk(varargin)
%FCN_BEAM_FE_ASSEMBLE_MK Assemble beam FE mass and stiffness matrices (M, K).
%
%   [M, K, active_dofs] = fcn_beam_fe_assemble_mk(Name,Value,...)
%
% Assembles full Euler–Bernoulli beam element matrices and returns reduced
% global matrices after applying boundary conditions by DOF selection.
%
% Name-Value inputs
%   'NodeCoordinates'     (1xN or Nx1 double) node positions x [m]
%   'ElasticModulus'      (1xNe double) Young's modulus per element [Pa]
%   'Density'             (1xNe double) density per element [kg/m^3]
%   'PoissonRatio'        (scalar double) currently unused (reserved)
%   'Area'                (1xNe double) cross-sectional area per element [m^2]
%   'MomentOfInertia'     (1xNe double) second moment per element [m^4]
%   'BoundaryConditions'  (char/string) 'free-free'|'clamped-free'|'clamped-clamped'
%   'BeamType'            (char/string) 'Euler-Bernoulli' (only supported)
%
% Outputs
%   M           Reduced global mass matrix for active DOFs
%   K           Reduced global stiffness matrix for active DOFs
%   active_dofs Indices into the full DOF ordering that are retained
%
% DOF ordering (Euler–Bernoulli)
%   Per node: [w, theta] where w is transverse displacement, theta is rotation.
%   Global DOFs: [w1, th1, w2, th2, ..., wN, thN].
%
% Requirements
%   Base MATLAB only (no toolboxes).
%
% Notes
%   - Timoshenko beam is not implemented.
%   - Boundary conditions are applied by DOF selection (not static condensation).

    p = inputParser;
    p.FunctionName = 'fcn_beam_fe_assemble_mk';

    addParameter(p, 'NodeCoordinates', [], @(x) isnumeric(x) && isvector(x) && numel(x) >= 2);
    addParameter(p, 'ElasticModulus',  [], @(x) isnumeric(x) && isvector(x));
    addParameter(p, 'Density',         [], @(x) isnumeric(x) && isvector(x));
    addParameter(p, 'PoissonRatio',    0.3, @(x) isnumeric(x) && isscalar(x));
    addParameter(p, 'Area',            [], @(x) isnumeric(x) && isvector(x));
    addParameter(p, 'MomentOfInertia', [], @(x) isnumeric(x) && isvector(x));
    addParameter(p, 'BoundaryConditions', '', @(s) (ischar(s) || isstring(s)));
    addParameter(p, 'BeamType', 'Euler-Bernoulli', @(s) (ischar(s) || isstring(s)));

    parse(p, varargin{:});

    xn = p.Results.NodeCoordinates(:).'; % row
    E  = p.Results.ElasticModulus(:).';
    rho = p.Results.Density(:).';
    A  = p.Results.Area(:).';
    I  = p.Results.MomentOfInertia(:).';
    bc = char(p.Results.BoundaryConditions);
    beam_type = char(p.Results.BeamType);

    N_nodes = numel(xn);
    N_e     = N_nodes - 1;

    if any(diff(xn) <= 0)
        error('NodeCoordinates must be strictly increasing.');
    end
    if ~(numel(E)==N_e && numel(rho)==N_e && numel(A)==N_e && numel(I)==N_e)
        error('ElasticModulus, Density, Area, MomentOfInertia must have length Ne = numel(xn)-1.');
    end

    switch beam_type
        case 'Euler-Bernoulli'
            dofs_per_node = 2;
        otherwise
            error('Beam type not implemented: %s', beam_type);
    end

    N_dofs = dofs_per_node * N_nodes;
    K_full = zeros(N_dofs, N_dofs);
    M_full = zeros(N_dofs, N_dofs);

    for e = 1:N_e
        Le = xn(e+1) - xn(e);
        rhoAe = rho(e) * A(e);
        EIe   = E(e)   * I(e);

        me = rhoAe * Le / 420 * [...
            156,    22*Le,   54,   -13*Le;
            22*Le,  4*Le^2,  13*Le, -3*Le^2;
            54,     13*Le,  156,   -22*Le;
            -13*Le, -3*Le^2, -22*Le, 4*Le^2];

        ke = EIe / Le^3 * [...
            12,    6*Le,  -12,   6*Le;
            6*Le,  4*Le^2, -6*Le, 2*Le^2;
            -12,   -6*Le,  12,   -6*Le;
            6*Le,  2*Le^2, -6*Le, 4*Le^2];

        idx = [2*e-1, 2*e, 2*(e+1)-1, 2*(e+1)];
        K_full(idx, idx) = K_full(idx, idx) + ke;
        M_full(idx, idx) = M_full(idx, idx) + me;
    end

    switch bc
        case 'clamped-clamped'
            active_dofs = 3:(N_dofs - 2);
        case 'clamped-free'
            active_dofs = 3:N_dofs;
        case 'free-free'
            active_dofs = 1:N_dofs;
        otherwise
            error('Boundary condition not implemented: %s', bc);
    end

    K = K_full(active_dofs, active_dofs);
    M = M_full(active_dofs, active_dofs);
end


