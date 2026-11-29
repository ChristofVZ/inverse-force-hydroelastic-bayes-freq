function setup = prepare_sbe_ar2_setup(Acell, bcell, Strue, a1, a2, opts)
% PREPARE_SBE_AR2_SETUP  Set up the second-order (AR(2)) SBE.
%
% CHANGED (revision): same initial-state and observation-covariance changes
% as prepare_sbe_rw_setup (x0 = 0, P0 = p0*I; Sigma_k = I for whitened
% systems; one shared floor otherwise). Use a1 = 2, a2 = -1 to match Tik-2.

    if nargin < 6
        opts = struct();
    end
    opts = default_solver_opts(opts);

    K = numel(Acell);
    Nb = size(Strue,2);
    Nx = 2*Nb;

    Astate = [a1*eye(Nb), a2*eye(Nb);
              eye(Nb),   zeros(Nb)];

    Rk_cell = cell(K,1);
    z_scale = ones(K,1);

    for k = 1:K
        z = bcell{k};
        if ~opts.unit_R
            z_scale(k) = max(mean(abs(z).^2), opts.sigma2_floor);
        end
        Rk_cell{k} = z_scale(k) * eye(numel(z));
    end

    switch char(opts.x0_mode)
        case "zero"
            x_init = zeros(Nb,1);
        case "oracle_first_line"
            warning('prepare_sbe_ar2_setup:oracle', ...
                'x0 uses the true spectrum. Do not use for reported results.');
            x_init = max(Strue(1,:).', 0);
        otherwise
            error('Unknown x0_mode: %s', opts.x0_mode);
    end
    x0_aug = [x_init; x_init];
    P0_aug = opts.p0 * eye(Nx);

    setup = struct();
    setup.Acell = Acell;
    setup.bcell = bcell;
    setup.K = K;
    setup.Nb = Nb;
    setup.Nx = Nx;
    setup.Astate = Astate;
    setup.x0_aug = x0_aug;
    setup.P0_aug = P0_aug;
    setup.Rk_cell = Rk_cell;
    setup.z_scale = z_scale;
    setup.Dbeta = direction_difference_operator(opts, Nb);   % REVISION 8
    setup.opts = opts;
end
