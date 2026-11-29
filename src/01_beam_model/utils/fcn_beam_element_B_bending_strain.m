function B = fcn_beam_element_B_bending_strain(L, xi, z)
%FCN_BEAM_ELEMENT_B_BENDING_STRAIN Element strain-displacement row for Euler–Bernoulli bending strain.
%
%   B = fcn_beam_element_B_bending_strain(L, xi, z)
%
% Returns the strain–displacement matrix row for bending strain of a
% 2-node Euler–Bernoulli beam element using Hermite shape functions:
%
%   ε_xx(xi) = -z * d^2 w / dx^2
%
% Inputs
%   L   (scalar double) element length [m], must be > 0
%   xi  (scalar double) normalized coordinate in [-1, 1]
%   z   (scalar double) distance from neutral axis [m] (e.g., radius for outer fiber)
%
% Output
%   B   (1 x 4 double) row mapping element DOFs [w1 θ1 w2 θ2] to ε_xx
%
% DOF ordering (Euler–Bernoulli)
%   Element DOFs: [w1, theta1, w2, theta2]
%
% Requirements
%   Base MATLAB only (no toolboxes).
%
% Notes
%   - This is a midpoint-evaluation-friendly utility used to build B_strain
%     operators over a full mesh.
%   - Timoshenko shear strain is not included here.

% ---- Input checks ----
if ~(isnumeric(L) && isscalar(L) && isfinite(L) && L > 0)
    error('L must be a positive finite scalar.');
end
if ~(isnumeric(xi) && isscalar(xi) && isfinite(xi) && xi >= -1 && xi <= 1)
    error('xi must be a finite scalar in [-1, 1].');
end
if ~(isnumeric(z) && isscalar(z) && isfinite(z))
    error('z must be a finite scalar.');
end

% Second derivative of Hermite shape functions wrt xi
d2N_dxi2 = [-6 + 12*xi, L*(-4 + 6*xi), 6 - 12*xi, L*(-2 + 6*xi)];

% Chain rule: d2/dx2 = (1/L^2) d2/dxi2
d2N_dx2 = (1 / L^2) * d2N_dxi2;

% Bending strain row
B = -z * d2N_dx2;

end
