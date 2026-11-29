function setup = prepare_tik_batch_setup_naive(Acell, bcell, order)
    K = numel(Acell);
    Nb = size(Acell{1},2);

    Wblocks = cell(K,1);
    rhs = zeros(Nb,K);

    Ablk = sparse([]);
    b_big = [];

    for k = 1:K
        Ak = Acell{k};
        bk = bcell{k};

        Wblocks{k} = sparse(Ak' * Ak);
        rhs(:,k) = Ak' * bk;

        Ablk = blkdiag(Ablk, sparse(Ak));
        b_big = [b_big; bk];
    end

    Wbig = blkdiag(Wblocks{:});
    rhs_big = rhs(:);

    if order == 1
        D = diff(speye(K), 1, 1);
    elseif order == 2
        D = diff(speye(K), 2, 1);
    else
        error('order must be 1 or 2');
    end

    Lf = D' * D;
    Lreg = kron(Lf, speye(Nb));

    setup = struct();
    setup.K = K;
    setup.Nb = Nb;
    setup.Wbig = Wbig;
    setup.rhs_big = rhs_big;
    setup.Lreg = sparse(Lreg);
    setup.Ablk = Ablk;
    setup.b_big = b_big;
    setup.M_total = numel(b_big);
end