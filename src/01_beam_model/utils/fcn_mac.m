function MAC = fcn_mac(phi1, phi2)
% phi1, phi2: mode shape matrices (each column is a mode shape)
% MAC: MAC matrix (size: nModes1 x nModes2)

    % Ensure inputs are complex if needed
    phi1 = complex(phi1);
    phi2 = complex(phi2);

    % Normalize mode shapes
    n1 = size(phi1, 2);
    n2 = size(phi2, 2);
    MAC = zeros(n1, n2);

    for i = 1:n1
        for j = 1:n2
            num = abs(phi1(:, i)' * phi2(:, j))^2;
            den = (phi1(:, i)' * phi1(:, i)) * (phi2(:, j)' * phi2(:, j));
            MAC(i, j) = num / den;
        end
    end
end