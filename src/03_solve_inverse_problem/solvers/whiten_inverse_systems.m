function [Aw, bw, winfo] = whiten_inverse_systems(Ah, bh, model, Syy, opts)
% WHITEN_INVERSE_SYSTEMS  Apply the observation covariance Sigma_k to the
% half-vectorised systems, so that every solver sees the same weighted
% misfit  sum_k || Sigma_k^(-1/2) (b_k - A_k s_k) ||^2.
%
% After whitening, Tikhonov (unweighted on the whitened data) and the SBE
% with Sigma_k = I (opts.unit_R = true) use IDENTICAL observation weighting.
%
% model (string):
%   "scalar_heuristic"  Sigma_k = sigma_k^2 I with
%                       sigma_k^2 = max(||b_k||^2 / (2 Ny^2), floor).
%                       This reproduces the original SBE weighting exactly.
%   "wishart_diag"      Diagonal Sigma_k from the variance of an averaged
%                       cross-spectral matrix (complex Wishart, N_avg
%                       averages), with plug-in Syy:
%                         Var(S_ii)            = S_ii^2 / N
%                         Var(sqrt2 Re S_ij)   = (S_ii S_jj + Re(S_ij^2)) / N
%                         Var(sqrt2 Im S_ij)   = (S_ii S_jj - Re(S_ij^2)) / N
%                       Needs Syy (Ny x Ny x K) and opts.n_averages.
%   "comet"             REVISION 3. Full matrix whitening of every frequency
%                       line (covariance matching, Ottersten, Stoica & Roy
%                       1998). Both sides of S_hat_k - R_k = sum_j s_kj A_kj
%                       are transformed as  X -> W X W  with W = S_hat_k^(-1/2),
%                       and scaled by sqrt(N). For a complex Wishart sample
%                       with N averages the error of S_hat_k then has
%                       (approximately) identity covariance: equal variance
%                       on every row and every frequency, no correlation.
%                       The observation model of the SBE (Sigma_k = I) and
%                       of Tikhonov is then correctly specified.
%                       Needs Syy and opts.n_averages. Requires N >= Ny
%                       (S_hat invertible); a small diagonal loading
%                       opts.comet_loading * tr(S)/Ny is added (default 1e-6).
%
% Ah, bh must come from hermitian_halfvec_systems (row order: diag Re,
% sqrt2*Re upper, sqrt2*Im upper, column-major upper triangle).

    if nargin < 5
        opts = struct();
    end
    if ~isfield(opts, 'sigma2_floor') || isempty(opts.sigma2_floor)
        opts.sigma2_floor = 1e-10;
    end

    K = numel(Ah);
    n = numel(bh{1});
    Ny = round(sqrt(n));
    if Ny^2 ~= n
        error('Expected Ny^2 rows (half-vectorised systems), got %d.', n);
    end

    Aw = cell(K,1);
    bw = cell(K,1);
    sd = zeros(n, K);

    switch char(model)
        case "none"
            % No weighting at all (the original Tikhonov behaviour).
            sd(:) = 1;

        case "global_scalar"
            % ONE variance for all frequencies, sigma^2 = mean_k ||b_k||^2/(2Ny^2).
            % Same relative weighting across frequency as unweighted
            % Tikhonov, but on a scale that suits the q/lambda grids.
            s2 = 0;
            for k = 1:K
                s2 = s2 + (bh{k}.'*bh{k}) / (2*Ny^2);
            end
            sd(:) = sqrt(max(s2 / K, opts.sigma2_floor));

        case "scalar_heuristic"
            for k = 1:K
                s2 = max((bh{k}.'*bh{k}) / (2*Ny^2), opts.sigma2_floor);
                sd(:,k) = sqrt(s2);
            end

        case "wishart_diag"
            if ~isfield(opts, 'n_averages') || isempty(opts.n_averages)
                error('wishart_diag needs opts.n_averages (number of averaged snapshots).');
            end
            N = opts.n_averages;
            [iu, ju] = find(triu(true(Ny), 1));
            for k = 1:K
                S = Syy(:,:,k);
                d = real(diag(S));
                v_diag = d.^2 / N;
                Sij = S(sub2ind([Ny Ny], iu, ju));
                prod_ij = d(iu) .* d(ju);
                v_re = (prod_ij + real(Sij.^2)) / N;
                v_im = (prod_ij - real(Sij.^2)) / N;
                v = max([v_diag; v_re; v_im], opts.sigma2_floor);
                sd(:,k) = sqrt(v);
            end

        case "comet"
            if ~isfield(opts, 'n_averages') || isempty(opts.n_averages)
                error('comet needs opts.n_averages (number of averaged snapshots).');
            end
            N = double(opts.n_averages);
            if ~isfield(opts, 'comet_loading') || isempty(opts.comet_loading)
                opts.comet_loading = 1e-6;
            end
            if N < Ny
                warning(['comet: N_r = %d < Ny = %d, so S_hat is singular and ' ...
                         'only the diagonal loading keeps it invertible.'], N, Ny);
            end
            idx_diag = sub2ind([Ny Ny], 1:Ny, 1:Ny).';
            [iu, ju] = find(triu(true(Ny), 1));
            idx_up = sub2ind([Ny Ny], iu, ju);
            nu = numel(idx_up);
            hv = @(X) [real(X(idx_diag)); sqrt(2)*real(X(idx_up)); sqrt(2)*imag(X(idx_up))];
            for k = 1:K
                S = Syy(:,:,k);
                S = (S + S') / 2;
                S = S + opts.comet_loading * real(trace(S)) / Ny * eye(Ny);
                [V, D] = eig(S, 'vector');
                D = max(real(D), realmin);
                Wh = V * diag(1 ./ sqrt(D)) * V';          % S^(-1/2)
                % Real n x n matrix of X -> h(Wh X Wh) on the half-vector space.
                Wk = zeros(n, n);
                for c = 1:n
                    u = zeros(n, 1); u(c) = 1;
                    X = zeros(Ny);
                    X(idx_diag) = u(1:Ny);
                    X(idx_up) = (u(Ny+1:Ny+nu) + 1i*u(Ny+nu+1:end)) / sqrt(2);
                    X = X + X' - diag(diag(X));
                    Wk(:, c) = hv(Wh * X * Wh);
                end
                Aw{k} = sqrt(N) * (Wk * Ah{k});
                bw{k} = sqrt(N) * (Wk * bh{k});
            end
            sd(:) = 1;   % (bookkeeping only; the transform is applied above)

        otherwise
            error('Unknown observation model: %s', model);
    end

    if ~strcmp(char(model), 'comet')
        for k = 1:K
            Aw{k} = Ah{k} ./ sd(:,k);
            bw{k} = bh{k} ./ sd(:,k);
        end
    end

    winfo = struct();
    winfo.model = char(model);
    winfo.sd = sd;
    winfo.sigma2_scalar = mean(sd.^2, 1).';
end
