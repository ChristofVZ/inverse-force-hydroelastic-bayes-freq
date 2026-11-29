function setup = prepare_tik_batch_setup(Acell, bcell, order, opts)
% PREPARE_TIK_BATCH_SETUP  Structured set-up for batch Tikhonov (Tik-1/Tik-2).
%
% REWRITTEN (revision). The normal-equation matrix
%
%     M(lambda) = blkdiag(A_k' A_k) + lambda * kron(D'D, I_Nb)
%
% is block-tridiagonal (order 1) or block-pentadiagonal (order 2) when the
% unknowns are ordered frequency by frequency, s = [s_1; s_2; ...; s_K].
% Everything that does not depend on lambda is assembled ONCE here, with a
% single sparse() call, so that each lambda costs one sparse Cholesky
% factorisation, O(K*Nb^3), the same order as the Kalman filter/smoother.
%
% The systems are expected to be whitened (whiten_inverse_systems), so the
% data term is the same weighted misfit that the SBE uses.
%
% The original implementation is kept as prepare_tik_batch_setup_naive.m
% for the timing comparison.

    if nargin < 4
        opts = struct();
    end
    opts = default_solver_opts(opts);

    K = numel(Acell);
    Nb = size(Acell{1},2);
    N = K*Nb;

    % --- Block-diagonal data term, assembled with one sparse() call -------
    nnz_blk = K*Nb*Nb;
    I = zeros(nnz_blk,1);
    J = zeros(nnz_blk,1);
    V = zeros(nnz_blk,1);
    rhs = zeros(N,1);
    bb = 0;
    n_rows = zeros(K,1);

    [jj, ii] = meshgrid(1:Nb, 1:Nb);
    ii = ii(:);
    jj = jj(:);

    for k = 1:K
        Ak = Acell{k};
        bk = bcell{k};
        Ck = Ak.' * Ak;
        Ck = 0.5*(Ck + Ck.');          % exact symmetry for Cholesky

        off = (k-1)*Nb;
        pos = (k-1)*Nb*Nb + (1:Nb*Nb);
        I(pos) = off + ii;
        J(pos) = off + jj;
        V(pos) = Ck(:);

        rhs(off + (1:Nb)) = Ak.' * bk;
        bb = bb + bk.'*bk;
        n_rows(k) = numel(bk);
    end
    Cblk = sparse(I, J, V, N, N);

    % --- Smoothness operator across frequency only -------------------------
    % REVISION 2: damped difference operators, the exact batch twins of
    % the SBE process models:
    %   order 1, rho:  rows [-rho, 1]          <->  s_k = rho*s_{k-1} + w_k
    %   order 2, r:    rows [r^2, -2r, 1]      <->  a1 = 2r, a2 = -r^2
    % rho = r = 1 gives the plain first/second differences (Tik-1, Tik-2).
    % rho, r < 1 also penalise the level of the spectrum, which removes the
    % directional null space that pure frequency smoothing leaves free.
    if order == 1
        rho = opts.rho;
        D = spdiags([-rho*ones(K,1), ones(K,1)], [0 1], K-1, K);
    elseif order == 2
        r = opts.ar2_r;
        D = spdiags([r^2*ones(K,1), -2*r*ones(K,1), ones(K,1)], [0 1 2], K-2, K);
    else
        error('order must be 1 or 2');
    end
    Lreg = kron(D.'*D, speye(Nb));
    % REVISION 8: smoothness across heading at every frequency line,
    % lambda * ||Db s_k||^2 (direction_difference_operator; none if mu = 0).
    Db = direction_difference_operator(opts, Nb);
    if ~isempty(Db)
        Lreg = Lreg + kron(speye(K), sparse(Db.' * Db));
    end

    % --- Fixed Rademacher probes for the Hutchinson trace estimate --------
    probes = [];
    if strcmp(char(opts.tik_trace), 'hutchinson')
        rng_state = rng;                 % do not disturb the caller's stream
        rng(opts.probe_seed, 'twister');
        probes = 2*(rand(N, opts.n_probe) > 0.5) - 1;
        rng(rng_state);
    end

    setup = struct();
    setup.K = K;
    setup.Nb = Nb;
    setup.order = order;
    setup.rho = opts.rho;
    setup.ar2_r = opts.ar2_r;
    setup.Cblk = Cblk;          % replaces Wbig
    setup.Wbig = Cblk;          % alias, for code that still reads Wbig
    setup.rhs_big = rhs;
    setup.Lreg = Lreg;
    setup.Acell = Acell;
    setup.bcell = bcell;
    setup.bb = bb;
    setup.M_total = sum(n_rows);
    setup.probes = probes;
    setup.opts = opts;
end
