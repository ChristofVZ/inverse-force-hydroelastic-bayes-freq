function setup = prepare_sbe_rw_setup(Acell, bcell, Strue, a, opts)
% PREPARE_SBE_RW_SETUP  Set up the first-order (AR(1)/random-walk) SBE.
%
% CHANGED (revision):
%   - Initial state now follows the paper: x0 = 0, P0 = p0*I (Eq. 53).
%     The previous version used x0 = max(Strue(1,:),0) with P0 = 1e-6*I,
%     i.e. it started from the true spectrum with high confidence.
%   - Strue is only used for its size.
%   - Observation covariance: Sigma_k = I when the systems are whitened
%     (opts.unit_R = true), otherwise sigma_k^2 I with one shared floor.

    if nargin < 5
        opts = struct();
    end
    opts = default_solver_opts(opts);

    K = numel(Acell);
    Nb = size(Strue,2);

    Rk_cell = cell(K,1);
    Ik_cell = cell(K,1);
    z_scale = ones(K,1);

    for k = 1:K
        z = bcell{k};
        if ~opts.unit_R
            z_scale(k) = max(mean(abs(z).^2), opts.sigma2_floor);
        end
        Rk_cell{k} = z_scale(k) * eye(numel(z));
        Ik_cell{k} = eye(Nb);
    end

    switch char(opts.x0_mode)
        case "zero"
            x0 = zeros(Nb,1);
        case "oracle_first_line"
            warning('prepare_sbe_rw_setup:oracle', ...
                'x0 uses the true spectrum. Do not use for reported results.');
            x0 = max(Strue(1,:).', 0);
        otherwise
            error('Unknown x0_mode: %s', opts.x0_mode);
    end
    P0 = opts.p0 * eye(Nb);

    setup = struct();
    setup.Acell = Acell;
    setup.bcell = bcell;
    setup.K = K;
    setup.Nb = Nb;
    setup.F = a*eye(Nb);
    setup.x0 = x0;
    setup.P0 = P0;
    setup.Rk_cell = Rk_cell;
    setup.Ik_cell = Ik_cell;
    setup.z_scale = z_scale;
    % REVISION 8: smoothness across heading, as pseudo-observations
    % 0 = sqrt(1/q) Db x_k + v_k at every line (exactly the Tikhonov term
    % lambda ||Db s_k||^2 with lambda = 1/q). Empty if mu_beta = 0.
    setup.Dbeta = direction_difference_operator(opts, Nb);
    setup.opts = opts;
end
