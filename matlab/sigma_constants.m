function [s0, s1, g2, G2] = sigma_constants(S)
%SIGMA_CONSTANTS  sigma0, sigma1: extreme eigenvalues of Q_L^{-1}S, and
%   gamma^2, Gamma^2: extreme eigenvalues of Q_p^{-1}S, on pressures with
%   the constant (hydrostatic) mode removed.  Dense: use for nc <= 7.
Ax = S.Ast(1:S.nu, 1:S.nu);
Rc = chol(Ax);
Bx = S.Bst(:, 1:S.nu); By = S.Bst(:, S.nu+1:end);
Y1 = Rc' \ full(Bx'); Y2 = Rc' \ full(By');
Sc = Y1'*Y1 + Y2'*Y2;  Sc = (Sc + Sc')/2;          % S = B A^{-1} B^T
qL = full(sum(S.Q, 2));
e  = sort(eig(Sc, diag(qL)));  s0 = e(2);  s1 = e(end);   % e(1) = 0 (constant mode)
Qp = full(S.Q); Qp = (Qp + Qp')/2;
e2 = sort(eig(Sc, Qp));        g2 = e2(2); G2 = e2(end);
end
