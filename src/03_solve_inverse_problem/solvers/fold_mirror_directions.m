function [Af, finfo] = fold_mirror_directions(Acell, beta_deg)
% FOLD_MIRROR_DIRECTIONS  Remove the port-starboard null space.
%
% For a structure that is symmetric about its longitudinal plane, with only
% vertical-plane responses measured, waves from beta and 360-beta give
% (almost) identical response cross-spectra: the columns of A_k for the two
% directions coincide, and s(beta) - s(360-beta) cannot be identified at
% ANY frequency. Smoothness across frequency (Tik-1/2, SBE) does not
% penalise that combination, so it is left to numerical noise.
%
% The folded unknown is
%     f(beta) = S(beta) + S(360 - beta),   beta in [beta_min, 180]
% (beam seas ... head seas), with columns (a(beta) + a(360-beta)) / 2 and
% the 180-deg column unchanged. With Capytaine RAOs the two columns are
% equal to mesh precision, so the average only removes numerical noise.
% The grid must be symmetric about 180 deg (e.g. 90:15:270).
%
% Outputs
%   Af     folded systems (same rows, fewer columns)
%   finfo  .beta_deg (folded grid, ascending), .jc, .jl, .jr (indices into
%          the original grid) - use fold_spectrum(S, finfo) for the truth.

    beta_deg = double(beta_deg(:));
    jc = find(abs(beta_deg - 180) < 1e-9);
    jr = find(beta_deg > 180 + 1e-9);
    jl = zeros(size(jr));
    for i = 1:numel(jr)
        m = find(abs(beta_deg - (360 - beta_deg(jr(i)))) < 1e-9, 1);
        if isempty(m)
            error('Direction grid is not symmetric about 180 deg: no mirror of %.6g.', ...
                beta_deg(jr(i)));
        end
        jl(i) = m;
    end
    if numel(jc) + numel(jr) + numel(jl) ~= numel(beta_deg)
        error('Direction grid is not symmetric about 180 deg.');
    end

    % Order the folded grid ascending on [beta_min, 180]: jl holds the
    % headings below 180 deg.
    [~, order] = sort(beta_deg(jl));
    jl = jl(order);
    jr = jr(order);

    K = numel(Acell);
    Af = cell(K,1);
    for k = 1:K
        A = Acell{k};
        Af{k} = [(A(:, jl) + A(:, jr)) / 2, A(:, jc)];
    end

    finfo = struct();
    finfo.beta_deg = [beta_deg(jl); beta_deg(jc)];
    finfo.jc = jc;
    finfo.jl = jl;
    finfo.jr = jr;
    finfo.description = 'f(beta) = S(beta) + S(360-beta), beta in [beta_min, 180] deg';
end
