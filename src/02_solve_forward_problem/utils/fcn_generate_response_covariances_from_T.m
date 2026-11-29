function [Syy, Ryy, Atilde, btilde] = fcn_generate_response_covariances_from_T(T_sensor, sdir, noise_sigma)
% Generate response cross-spectral matrices from a directional response operator.
%
% Inputs:
%   T_sensor    [Nw x Nb x Ny]
%               T(k,j,:) maps scalar wave amplitude A(k,j) to sensor response.
%   sdir        [Nw x Nb]
%               Line-power weights E{|A(k,j)|^2}.
%   noise_sigma [Ny x 1] frequency-domain noise std per sensor channel.
%
% Outputs:
%   Syy         [Ny x Ny x Nw]
%   Ryy         [Ny x Ny x Nw]
%   Atilde      [Ny*Ny x Nb x Nw], columns vec(T_kj*T_kj')
%   btilde      [Ny*Ny x Nw], vec(Syy(:,:,k)-Ryy(:,:,k))

[Nw, Nb, Ny] = size(T_sensor);
if ~isequal(size(sdir), [Nw, Nb])
    error('sdir must have size [Nw x Nb].');
end
noise_sigma = noise_sigma(:);
if numel(noise_sigma) ~= Ny
    error('noise_sigma must have length Ny.');
end

Syy = complex(zeros(Ny, Ny, Nw));
Ryy = complex(zeros(Ny, Ny, Nw));
Atilde = complex(zeros(Ny*Ny, Nb, Nw));
btilde = complex(zeros(Ny*Ny, Nw));

Rbase = diag(noise_sigma.^2);

for k = 1:Nw
    Ryy(:,:,k) = Rbase;

    for j = 1:Nb
        tkj = squeeze(T_sensor(k,j,:));
        Ckj = tkj * tkj';
        Atilde(:,j,k) = Ckj(:);
        Syy(:,:,k) = Syy(:,:,k) + sdir(k,j) * Ckj;
    end

    btilde(:,k) = reshape(Syy(:,:,k) - Ryy(:,:,k), [], 1);
end
end
