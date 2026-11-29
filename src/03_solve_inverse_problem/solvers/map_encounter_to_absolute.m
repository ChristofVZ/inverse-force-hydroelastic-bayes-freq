function S = map_encounter_to_absolute(E, lines, a, omega_abs)
% MAP_ENCOUNTER_TO_ABSOLUTE  Directional spectrum from the encounter to the
% absolute frequency domain (REVISION 7).
%
%   S = map_encounter_to_absolute(E, lines, a, omega_abs)
%
%   E          [K x Nb]  spectrum on the encounter-frequency lines, E(omega_e, beta_j)
%   lines      [K]       encounter-frequency lines omega_e
%   a          [Nb]      encounter coefficient per heading: omega_e = omega + a omega^2
%                        (a = U |cos beta| / g, head to beam seas; a = 0 at U = 0)
%   omega_abs  [Nw]      absolute frequency grid
%   S          [Nw x Nb] S(omega, beta_j) = E(omega_e(omega), beta_j) * J,
%                        J = d omega_e / d omega = 1 + 2 a omega
%
% Energy is conserved (S d omega = E d omega_e). The map is one-to-one for
% head to beam seas. E is interpolated linearly between the lines; outside
% the lines (below the first line, above the encounter cap) S = 0. At U = 0
% (a = 0, lines = omega_abs) S = E exactly.
    lines = double(lines(:));
    omega_abs = double(omega_abs(:));
    a = double(a(:)).';
    if size(E, 1) ~= numel(lines)
        error('E has %d rows but there are %d lines.', size(E, 1), numel(lines));
    end
    if numel(a) ~= size(E, 2)
        error('a has %d entries but E has %d headings.', numel(a), size(E, 2));
    end
    S = zeros(numel(omega_abs), size(E, 2));
    for j = 1:size(E, 2)
        we = omega_abs + a(j) * omega_abs.^2;
        J = 1 + 2 * a(j) * omega_abs;
        if a(j) == 0 && numel(lines) == numel(omega_abs) && ...
                max(abs(lines - omega_abs)) <= 1e-10
            S(:, j) = E(:, j);
        else
            S(:, j) = interp1(lines, double(E(:, j)), we, 'linear', 0) .* J;
        end
    end
end
