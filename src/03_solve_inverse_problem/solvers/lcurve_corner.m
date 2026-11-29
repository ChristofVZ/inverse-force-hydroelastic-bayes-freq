function [i_best, kappa] = lcurve_corner(res_norm, sol_seminorm)
% LCURVE_CORNER  Index of the L-curve corner (maximum curvature).
%
% res_norm      ||A s - b|| for each lambda on the grid (ascending lambda)
% sol_seminorm  ||D s||      for each lambda (Tik-0: ||s||)
%
% Curvature of (x, y) = (log res, log seminorm) as a function of
% t = grid index, with central differences. The endpoints are excluded.

    x = log(max(res_norm(:), realmin));
    y = log(max(sol_seminorm(:), realmin));
    n = numel(x);
    kappa = -inf(n,1);
    if n < 5
        [~, i_best] = min(abs(x - mean(x)));
        return;
    end
    dx = gradient(x); dy = gradient(y);
    ddx = gradient(dx); ddy = gradient(dy);
    k = (dx .* ddy - ddx .* dy) ./ max((dx.^2 + dy.^2).^(1.5), realmin);
    kappa(2:n-1) = k(2:n-1);
    [~, i_best] = max(kappa);
end
