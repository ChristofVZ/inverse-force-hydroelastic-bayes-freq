function ls = solve_ls_vector_per_freq(Acell, bcell, Strue, use_nonnegative_clipping)
% =========================================================================
% PER-FREQUENCY LEAST-SQUARES SOLVER
%
% Solves, for each frequency k:
%       min_x ||Ak x - bk||_2^2
%
% If use_nonnegative_clipping is true, the unconstrained LS solution is
% clipped afterward. This is NOT the same as exact NNLS, but keeps the
% behaviour consistent with your Tik-0 helper.
% =========================================================================

    K = numel(Acell);
    Nb = size(Strue, 2);

    Shat = zeros(K, Nb);
    residual = zeros(K,1);

    for k = 1:K
        Ak = Acell{k};
        bk = bcell{k};

        % Robust LS solve
        x = real(Ak \ bk);

        if use_nonnegative_clipping
            x = max(x, 0);
        end

        Shat(k,:) = x.';
        residual(k) = norm(Ak*x - bk);
    end

    relerr = norm(Shat - Strue, 'fro') / max(norm(Strue, 'fro'), eps);

    ls = struct();
    ls.shat = Shat;
    ls.relerr = relerr;
    ls.residual_per_freq = residual;
    ls.residual_total = norm(residual);
end