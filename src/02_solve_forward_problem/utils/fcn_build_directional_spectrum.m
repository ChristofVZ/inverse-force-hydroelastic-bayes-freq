function sdir = fcn_build_directional_spectrum(omega_abs, S_eta_abs, beta_deg, case_type, beta_mean_deg, spread_s)
% sdir: [Nw x Nb]

omega_abs = omega_abs(:);
S_eta_abs = S_eta_abs(:);
beta_deg = beta_deg(:).';

Nw = numel(omega_abs);
Nb = numel(beta_deg);

switch lower(case_type)

    case 'unidirectional'
        sdir = zeros(Nw, Nb);
        [~, j0] = min(abs(beta_deg - beta_mean_deg));
        sdir(:,j0) = S_eta_abs;

    case 'multidirectional'
        theta = deg2rad(beta_deg - beta_mean_deg);
        D = cos(theta/2).^(2*spread_s);
        D(abs(theta) > pi) = 0;
        D = max(D, 0);

        dbeta = mean(diff(deg2rad(beta_deg)));
        D = D / trapz(deg2rad(beta_deg), D);

        sdir = S_eta_abs .* D;   % implicit expansion [Nw x Nb]

    otherwise
        error('Unknown case_type: %s', case_type);
end
end