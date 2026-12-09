function [s0, s1] = sigma_eigs(S)
%SIGMA_EIGS  sigma0, sigma1 = extreme eigenvalues of Q_L^{-1} S on pressures
%   without the constant mode, WITHOUT forming the dense S = B A^{-1} B'.
%   Uses eigs on v -> Q_L^{-1/2} B A^{-1} B' Q_L^{-1/2} v (one sparse
%   Cholesky of A); the constant mode is shifted up out of the way.
Ax = S.Ast(1:S.nu, 1:S.nu);
[R, ~, perm] = chol(Ax, 'vector');
Asolve = @(r) solveA(R, perm, r);
Bx = S.Bst(:, 1:S.nu); By = S.Bst(:, S.nu+1:end);
qL = full(sum(S.Q, 2)); d = 1 ./ sqrt(qL);
w = sqrt(qL); w = w / norm(w);                    % constant mode in scaled variables
Sop = @(v) d .* (Bx*Asolve(Bx'*(d.*v)) + By*Asolve(By'*(d.*v)));
op  = @(v) Sop(v) + 10 * w * (w' * v);           % shift the zero eigenvalue to 10
o = struct('tol', 1e-8, 'maxit', 1000, 'issym', true);
s1 = eigs(Sop, S.np, 1, 'la', o);
s0 = eigs(op,  S.np, 1, 'sa', o);
end

function x = solveA(R, perm, r)
x = zeros(size(r)); x(perm) = R \ (R' \ r(perm));
end
