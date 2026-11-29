function out = fcn_encounter_frf(action, varargin)
%FCN_ENCOUNTER_FRF  Modal FRF at arbitrary encounter frequencies.
%
%   tab = fcn_encounter_frf('tables', forward)
%   H   = fcn_encounter_frf('frf', tab, omega_e)        % [Nq x Nm x Nm]
%   [w, J] = fcn_encounter_frf('absolute', forward, jf, omega_e)
%
% REVISION 6 (encounter domain). The forward operator stores the modal FRF
% H = Z^-1 at the encounter frequencies of the absolute-frequency grid,
%   Z(w) = -w^2 (Mr + Mh(w)) + i w (Cr + Ch(w)) + (Kr + Kh),   w = omega_e.
% Mr, Cr, Kr (diagonal, dry modal) and Kh are known, so the hydrodynamic
% added mass Mh(w) and damping Ch(w) follow exactly from the stored H:
%   Zh = H^-1 - (-w^2 Mr + i w Cr + Kr + Kh),  Mh = -Re(Zh)/w^2,  Ch = Im(Zh)/w.
% 'tables' collects (w, Mh, Ch) from the beam-sea and head-sea headings
% (together they cover the full range of encounter frequencies).
% 'frf' interpolates Mh and Ch (smooth in w) and rebuilds H exactly at the
% requested w, so resonance peaks are not smeared by interpolating H itself.
% 'absolute' maps encounter to absolute frequency for heading index jf,
%   omega_e = omega + a omega^2  (a = U|cos beta|/g, head to beam seas),
% and returns J = d omega_e / d omega = 1 + 2 a omega.

    switch lower(char(action))
        case 'tables'
            out = local_tables(varargin{1});
        case 'frf'
            out = local_frf(varargin{1}, varargin{2});
        case 'absolute'
            [w, J] = local_absolute(varargin{:});
            out = {w, J};
        otherwise
            error('Unknown action: %s', action);
    end
end

function tab = local_tables(forward)
    H = forward.H_modal_abs_beta;                  % [Nw x Nb x Nm x Nm]
    xe = double(forward.omega_enc_abs_beta);        % [Nw x Nb]
    Nm = size(H, 3);
    Mr = diag(double(forward.Mr(1:Nm)));
    Cr = diag(double(forward.Cr(1:Nm)));
    Kr = diag(double(forward.Kr(1:Nm)));
    Kh = double(forward.Kh(1:Nm, 1:Nm));
    % Headings with the lowest and the highest encounter frequencies.
    [~, jlo] = min(min(xe, [], 1));
    [~, jhi] = max(max(xe, [], 1));
    js = unique([jlo jhi]);
    w = []; Mh = []; Ch = [];
    for j = js
        for k = 1:size(H, 1)
            wk = xe(k, j);
            if ~(isfinite(wk) && wk > 0), continue; end
            Hk = reshape(H(k, j, :, :), Nm, Nm);
            Zh = (Hk \ eye(Nm)) - (-(wk^2)*Mr + 1i*wk*Cr + Kr + Kh);
            w(end+1, 1) = wk; %#ok<AGROW>
            Mh(end+1, :) = reshape(-real(Zh)/wk^2, 1, []); %#ok<AGROW>
            Ch(end+1, :) = reshape(imag(Zh)/wk, 1, []); %#ok<AGROW>
        end
    end
    [w, iu] = unique(round(w, 12));
    tab = struct('w', w, 'Mh', Mh(iu, :), 'Ch', Ch(iu, :), ...
        'Mr', Mr, 'Cr', Cr, 'Kr', Kr, 'Kh', Kh, 'Nm', Nm);
end

function H = local_frf(tab, we)
    we = double(we(:));
    wq = min(max(we, tab.w(1)), tab.w(end));       % hold the end values outside
    Mh = interp1(tab.w, tab.Mh, wq, 'pchip');
    Ch = interp1(tab.w, tab.Ch, wq, 'pchip');
    Nm = tab.Nm;
    H = complex(zeros(numel(we), Nm, Nm), 0);
    I = eye(Nm);
    for q = 1:numel(we)
        w = we(q);
        Z = -(w^2) * (tab.Mr + reshape(Mh(q, :), Nm, Nm)) ...
            + 1i*w * (tab.Cr + reshape(Ch(q, :), Nm, Nm)) + tab.Kr + tab.Kh;
        H(q, :, :) = reshape(Z \ I, 1, Nm, Nm);
    end
end

function [w, J] = local_absolute(forward, jf, we)
    om = double(forward.omega_abs(:));
    xe = double(forward.omega_enc_abs_beta(:, jf));
    ok = isfinite(xe) & om > 0;
    a = median((xe(ok) - om(ok)) ./ om(ok).^2);
    we = double(we(:));
    if abs(a) < 1e-12
        w = we;
    else
        w = (-1 + sqrt(1 + 4*a*we)) ./ (2*a);
    end
    J = 1 + 2*a*w;
end
