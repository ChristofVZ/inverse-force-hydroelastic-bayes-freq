function MAC = fcn_mac(A, B)
%FCN_MAC  Modal Assurance Criterion (MAC).
%
% MAC = fcn_mac(A) computes MAC between columns of A.
% MAC = fcn_mac(A,B) computes MAC between columns of A and B.

if nargin < 2 || isempty(B)
    B = A;
end

Gaa = (A' * A);
Gbb = (B' * B);
Gab = (A' * B);

den = (diag(Gaa) * diag(Gbb).');
MAC = abs(Gab).^2 ./ (den + eps);
end
