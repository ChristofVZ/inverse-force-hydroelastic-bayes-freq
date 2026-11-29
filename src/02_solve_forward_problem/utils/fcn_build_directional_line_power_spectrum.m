function [sdir, directional] = fcn_build_directional_line_power_spectrum(omega_abs, S_eta_abs, beta_deg, case_type, beta_mean_deg, spread_s)
% Build directional wave line-power weights used in the response CSD.
%
% sdir(k,j) represents E{|A(k,j)|^2}. Therefore:
%   unidirectional:   sdir(k,j0) = 2*S_eta_abs(k)*DeltaOmega
%   multidirectional: sdir(k,j)  = 2*S_eta_abs(k)*D(beta_j)*DeltaOmega*DeltaBeta
%
% Inputs:
%   omega_abs      [Nw x 1] absolute angular frequency grid [rad/s]
%   S_eta_abs      [Nw x 1] one-sided wave spectrum on omega_abs
%   beta_deg       [1 x Nb] directional grid [deg]
%   case_type      "unidirectional" or "multidirectional"
%   beta_mean_deg  mean/head direction [deg]
%   spread_s       cosine spreading exponent parameter

omega_abs = omega_abs(:);
S_eta_abs = S_eta_abs(:);
beta_deg = beta_deg(:).';

Nw = numel(omega_abs);
Nb = numel(beta_deg);

if numel(S_eta_abs) ~= Nw
    error('S_eta_abs must have same length as omega_abs.');
end
if Nw < 2
    error('omega_abs must contain at least two points.');
end
if Nb < 1
    error('beta_deg must contain at least one direction.');
end

DeltaOmega = mean(diff(omega_abs));
if Nb > 1
    beta_rad = deg2rad(beta_deg);
    DeltaBeta = mean(diff(beta_rad));
else
    beta_rad = deg2rad(beta_deg);
    DeltaBeta = 1.0;
end

switch lower(string(case_type))
    case "unidirectional"
        D = zeros(1, Nb);
        [~, j0] = min(abs(beta_deg - beta_mean_deg));
        D(j0) = 1 / DeltaBeta;  % so D(j0)*DeltaBeta = 1
        sdir = zeros(Nw, Nb);
        sdir(:,j0) = 2 * S_eta_abs * DeltaOmega;

    case "multidirectional"
        theta = deg2rad(beta_deg - beta_mean_deg);
        D_raw = cos(theta/2).^(2*spread_s);
        D_raw(abs(theta) > pi) = 0;
        D_raw = max(D_raw, 0);

        area = trapz(beta_rad, D_raw);
        if ~(isfinite(area) && area > 0)
            error('Directional spreading normalization failed.');
        end
        D = D_raw / area;
        sdir = 2 * S_eta_abs * DeltaOmega .* (D * DeltaBeta);

    otherwise
        error('Unknown case_type: %s', string(case_type));
end

directional = struct();
directional.case_type = string(case_type);
directional.beta_deg = beta_deg;
directional.beta_rad = beta_rad;
directional.beta_mean_deg = beta_mean_deg;
directional.spread_s = spread_s;
directional.D = D;
directional.DeltaOmega = DeltaOmega;
directional.DeltaBeta = DeltaBeta;
directional.notes = "sdir stores line-power weights E{|A(k,j)|^2}, not spectral density.";
end
