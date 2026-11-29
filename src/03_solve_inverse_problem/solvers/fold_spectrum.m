function Sf = fold_spectrum(S, finfo)
% FOLD_SPECTRUM  Fold a directional spectrum [K x Nbeta] onto beta <= 180 deg
% with the indices from fold_mirror_directions: f = S(beta) + S(360-beta).
    Sf = [S(:, finfo.jl) + S(:, finfo.jr), S(:, finfo.jc)];
end
