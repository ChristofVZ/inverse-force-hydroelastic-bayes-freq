function [Ah, bh, info] = hermitian_halfvec_systems(Acell, bcell)
% HERMITIAN_HALFVEC_SYSTEMS  Remove the redundancy of the Re/Im stacking.
%
% The inverse systems are built by stacking
%       [real(vec(X)); imag(vec(X))]          (2*Ny^2 rows)
% for a Hermitian Ny x Ny matrix X. That contains Ny rows that are always
% zero (imag of the diagonal) and every off-diagonal entry twice.
%
% This function maps every column of A_k and b_k to the real
% half-vectorisation
%       h(X) = [ diag(X);
%                sqrt(2) * real(X(i<j));
%                sqrt(2) * imag(X(i<j)) ]      (Ny^2 rows)
% for which ||h(X)||_2 = ||X||_F = ||[real(vec X); imag(vec X)]||_2.
%
% Consequences (checked numerically):
%   - least-squares / Tikhonov objectives are unchanged;
%   - the Kalman posterior mean is unchanged and the log-likelihood changes
%     only by a constant independent of q, PROVIDED sigma_k^2 is computed as
%     ||b_k||^2 / (2*Ny^2) (see whiten_inverse_systems);
%   - the number of rows halves, so the innovation matrix in the Kalman
%     filter is Ny^2 x Ny^2 instead of 2Ny^2 x 2Ny^2 (about 8x cheaper).

    K = numel(Acell);
    n_rows = size(Acell{1}, 1);
    Ny = round(sqrt(n_rows/2));
    if 2*Ny^2 ~= n_rows
        error(['Expected 2*Ny^2 rows ([real(vec); imag(vec)] stacking), ' ...
               'got %d.'], n_rows);
    end

    % Column-major linear indices of the diagonal and strict upper triangle.
    idx_diag = sub2ind([Ny Ny], 1:Ny, 1:Ny).';
    [iu, ju] = find(triu(true(Ny), 1));
    idx_up = sub2ind([Ny Ny], iu, ju);

    rows_re_diag = idx_diag;               % real part block
    rows_re_up = idx_up;
    rows_im_up = Ny^2 + idx_up;            % imaginary part block

    sel = [rows_re_diag; rows_re_up; rows_im_up];
    scale = [ones(Ny,1); sqrt(2)*ones(numel(idx_up),1); sqrt(2)*ones(numel(idx_up),1)];

    Ah = cell(K,1);
    bh = cell(K,1);
    for k = 1:K
        Ah{k} = scale .* Acell{k}(sel, :);
        bh{k} = scale .* bcell{k}(sel);
    end

    info = struct();
    info.Ny = Ny;
    info.n_rows_before = n_rows;
    info.n_rows_after = Ny^2;
    info.row_order = "diag (Re), sqrt2*Re upper, sqrt2*Im upper; column-major";
    info.pair_i = [ (1:Ny).'; iu; iu ];
    info.pair_j = [ (1:Ny).'; ju; ju ];
    info.part = [ repmat({'re'}, Ny, 1); repmat({'re'}, numel(iu), 1); repmat({'im'}, numel(iu), 1) ];
end
