function R = solve_gmg_minres(S, opt, tol)
%SOLVE_GMG_MINRES  MINRES (IFISS est_minres) with P = diag(Ahat, Ahat, Q_L).
%   Returns iterations, setup/solve times and the Ritz values of P^{-1}K.
tic;
mg = gmg_setup(S, opt);
qL = full(sum(S.Q, 2));                    % lumped pressure mass matrix
R.tsetup = toc;
aparams = struct('mg', mg); qparams = struct('qL', qL);
% relative tolerance in the P^{-1}-norm
b = [S.fst; S.gst];
Pb = [m_gmg_vel(S.fst, aparams); m_lumped(S.gst, qparams)];
abstol = tol * sqrt(b' * Pb);
tic;
[x, resvec, ~, ~, ~, T] = est_minres_T(S.Ast, S.Bst', sparse(S.np,S.np), ...
     S.fst, S.gst, 0, 0, 500, abstol, 'stokes', ...
     'm_gmg_vel', aparams, 'm_lumped', qparams);
R.tsolve = toc;
R.its = numel(resvec) - 1;
ritz = eig(T); neg = ritz(ritz < 0); pos = ritz(ritz > 0);
R.a = -min(neg); R.b = -max(neg); R.c = min(pos); R.d = max(pos);
R.mg = mg; R.x = x;
end
