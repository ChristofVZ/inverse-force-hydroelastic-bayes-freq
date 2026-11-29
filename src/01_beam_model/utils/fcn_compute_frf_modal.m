function [H, Z] = fcn_compute_frf_modal(varargin)
%FCN_COMPUTE_FRF_MODAL Compute modal frequency response function including hydrodynamics.
%
%   [H, Z] = fcn_compute_frf_modal(Name,Value,...)
%
% Computes the modal FRF H(ω) = Z(ω)^{-1} where the (complex) dynamic stiffness is:
%   Z(ω) = -(ω^2) (Mr + Mh(ω)) + i ω (Cr + Ch(ω)) + (Kr + Kh)
%
% Name-Value inputs
%   'FrequencyAxis'         (Nf x 1 double) frequency vector [Hz]
%   'ModalMass'             (Nm x 1 double) modal masses (diagonal entries) or (Nm x Nm double) diagonal matrix
%   'ModalDamping'          (Nm x 1 double) modal damping (diagonal entries) or (Nm x Nm double) diagonal matrix
%   'ModalStiffness'        (Nm x 1 double) modal stiffness (diagonal entries) or (Nm x Nm double) diagonal matrix
%   'AddedMass'             (Nf x Nm x Nm) or (Nm x Nm x Nf) hydrodynamic added mass Mh(ω)
%   'RadiationDamping'      (Nf x Nm x Nm) or (Nm x Nm x Nf) hydrodynamic radiation damping Ch(ω)
%   'HydrostaticStiffness'  (Nm x Nm double) hydrostatic stiffness Kh (frequency-independent)
%
% Outputs
%   H   (Nf x Nm x Nm) modal FRF, H(fi,:,:) = inv(Z(ω_fi))
%   Z   (Nf x Nm x Nm) dynamic stiffness matrices
%
% Requirements
%   Base MATLAB only (no toolboxes).
%
% Notes
%   - Uses linear solves (A\I) instead of inv(A) for numerical stability.
%   - Accepts Mh/Ch arrays with frequency either as the first or last dimension.
%   - Expects FrequencyAxis in Hz; internally uses ω = 2πf.
%   - Typical usage is for bending modes, but function is generic in Nm.

% ---- Parse inputs ----
p = inputParser;
p.FunctionName = 'fcn_compute_frf_modal';

addParameter(p, 'FrequencyAxis', [], @(x) isnumeric(x) && isvector(x) && ~isempty(x));
addParameter(p, 'ModalMass', [], @(x) isnumeric(x) && ~isempty(x));
addParameter(p, 'ModalDamping', [], @(x) isnumeric(x) && ~isempty(x));
addParameter(p, 'ModalStiffness', [], @(x) isnumeric(x) && ~isempty(x));
addParameter(p, 'AddedMass', [], @(x) isnumeric(x) && ndims(x)==3);
addParameter(p, 'RadiationDamping', [], @(x) isnumeric(x) && ndims(x)==3);
addParameter(p, 'HydrostaticStiffness', [], @(x) isnumeric(x) && ismatrix(x));

parse(p, varargin{:});

f_Hz = p.Results.FrequencyAxis(:);
Nf = numel(f_Hz);
omega = 2*pi*f_Hz;

Mr_in = p.Results.ModalMass;
Cr_in = p.Results.ModalDamping;
Kr_in = p.Results.ModalStiffness;

Mh_in = p.Results.AddedMass;
Ch_in = p.Results.RadiationDamping;
Kh    = p.Results.HydrostaticStiffness;

% ---- Normalize Mr/Cr/Kr to diagonal matrices ----
Mr = local_as_diag_matrix(Mr_in, 'ModalMass');
Cr = local_as_diag_matrix(Cr_in, 'ModalDamping');
Kr = local_as_diag_matrix(Kr_in, 'ModalStiffness');

Nm = size(Mr,1);

% ---- Basic checks ----
if size(Cr,1) ~= Nm || size(Kr,1) ~= Nm
    error('Modal matrices must have consistent size. Mr=%s Cr=%s Kr=%s', ...
        mat2str(size(Mr)), mat2str(size(Cr)), mat2str(size(Kr)));
end
if ~isequal(size(Kh), [Nm Nm])
    error('HydrostaticStiffness must be (Nm x Nm). Got %s, expected %dx%d.', mat2str(size(Kh)), Nm, Nm);
end

% ---- Normalize Mh/Ch to (Nf x Nm x Nm) ----
Mh = local_as_NfNmNm(Mh_in, Nf, Nm, 'AddedMass');
Ch = local_as_NfNmNm(Ch_in, Nf, Nm, 'RadiationDamping');

% ---- Allocate outputs ----
H = zeros(Nf, Nm, Nm);
Z = zeros(Nf, Nm, Nm);

I = eye(Nm);

for fi = 1:Nf
    om = omega(fi);

    Mhf = squeeze(Mh(fi,:,:));
    Chf = squeeze(Ch(fi,:,:));

    A = -(om^2) * (Mr + Mhf) + 1i*om*(Cr + Chf) + (Kr + Kh);

    Z(fi,:,:) = A;

    % Solve A * X = I rather than inv(A)
    H(fi,:,:) = A \ I;
end

end

% ========================= Local helpers =========================

function D = local_as_diag_matrix(x, label)
% Accepts vector or square matrix. If vector, returns diag(vector).
    if isvector(x)
        v = x(:);
        D = diag(v);
        return;
    end
    if ismatrix(x) && size(x,1)==size(x,2)
        D = x;
        return;
    end
    error('%s must be a vector (Nm) or square (Nm x Nm) matrix. Got size %s.', label, mat2str(size(x)));
end

function A = local_as_NfNmNm(raw, Nf, Nm, label)
% Normalize 3D array to (Nf x Nm x Nm). Accepts (Nf x Nm x Nm) or (Nm x Nm x Nf).
    sz = size(raw);
    if ndims(raw) ~= 3
        error('%s must be 3D. Got ndims=%d size=%s.', label, ndims(raw), mat2str(sz));
    end

    % Case 1: already (Nf x Nm x Nm)
    if isequal(sz, [Nf, Nm, Nm])
        A = raw;
        return;
    end

    % Case 2: (Nm x Nm x Nf)
    if isequal(sz, [Nm, Nm, Nf])
        A = permute(raw, [3 1 2]);
        return;
    end

    error('%s has unsupported shape %s. Expected (Nf x Nm x Nm) or (Nm x Nm x Nf) with Nf=%d Nm=%d.', ...
        label, mat2str(sz), Nf, Nm);
end
