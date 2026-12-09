function [a0, a1, rho] = mg_constants(mg)
%MG_CONSTANTS  alpha0, alpha1 = extreme eigenvalues of Ahat^{-1}A, and
%   rho = ||I - Ahat^{-1}A||_A = max(1 - alpha0, alpha1 - 1).
n = mg.nu;
fun = @(v) gmg_apply(mg, mg.A * v);
o = struct('tol', 1e-6, 'maxit', 500);
a1 = real(eigs(fun, n, 1, 'lr', o));
a0 = real(eigs(fun, n, 1, 'sr', o));
rho = max(1 - a0, a1 - 1);
end
