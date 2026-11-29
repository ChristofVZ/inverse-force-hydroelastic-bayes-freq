function Db = direction_difference_operator(opts, Nb)
% DIRECTION_DIFFERENCE_OPERATOR  Smoothness across heading (REVISION 8).
%
%   Db = direction_difference_operator(opts, Nb)
%
% Returns the (Nb-1) x Nb operator whose rows are weighted differences of
% neighbouring headings,
%       row j:  sqrt(mu) * (beta_ref / dbeta_j) * (s_{j+1} - s_j),
% so that the penalty lambda * ||Db s_k||^2 is added at every frequency
% line k, next to the frequency penalty lambda * ||D s||^2 of Tik-1/Tik-2
% (and lambda * ||s||^2 of Tik-0). mu = opts.mu_beta sets the weight of
% direction relative to frequency; mu = 0 switches it off (Db = []).
%
% Scaling: dividing by the heading spacing (in units of beta_ref = 15 deg)
% makes a smooth spreading function cost about the same, relative to the
% frequency penalty, on a 5-deg and on a 15-deg grid: the differences are
% smaller on a fine grid, but there are more of them.
%
% opts.beta_deg must list the (folded) inverse headings in the column order
% of the systems. Headings are not wrapped (folded grids run beam to head).
%
% opts.beta_scale (optional, default ones): the differences are taken of
% scale .* s. On a folded grid the unknown is f = S(beta) + S(360-beta),
% but the 180-deg column holds S(180) alone (it is its own mirror), so f
% would drop by about a factor 2 at 180 deg. With beta_scale = 2 at 180 deg
% the penalty compares like with like (REVISION 10).
    Db = [];
    if ~isfield(opts, 'mu_beta') || isempty(opts.mu_beta) || opts.mu_beta <= 0 || Nb < 2
        return;
    end
    if ~isfield(opts, 'beta_deg') || numel(opts.beta_deg) ~= Nb
        error(['opts.beta_deg must give the %d inverse headings when mu_beta > 0 ' ...
               '(set solver_opts.beta_deg in Script 03).'], Nb);
    end
    if isfield(opts, 'beta_ref_deg') && ~isempty(opts.beta_ref_deg)
        bref = double(opts.beta_ref_deg);
    else
        bref = 15;
    end
    b = double(opts.beta_deg(:));
    db = diff(b);
    if any(db <= 0)
        error('opts.beta_deg must be strictly increasing.');
    end
    w = sqrt(double(opts.mu_beta)) * (bref ./ db);
    Db = spdiags([-w, w], [0 1], Nb-1, Nb);
    Db = full(Db);
    if isfield(opts, 'beta_scale') && ~isempty(opts.beta_scale)
        sc = double(opts.beta_scale(:));
        if numel(sc) ~= Nb
            error('opts.beta_scale must have %d entries.', Nb);
        end
        Db = Db * diag(sc);
    end
end
