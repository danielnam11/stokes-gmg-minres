function mg = gmg_setup(S, opt)
%GMG_SETUP  Geometric multigrid for one velocity component.
%   IFISS pieces: mg_prolong (bilinear interpolation), mg_diff_setup
%   (re-discretized coarse Laplacians), exact solve on the coarsest grid.
%   opt.smoother : 'jac'  damped Jacobi, omega = 8/9 (IFISS default)
%                  'jac1' Jacobi, omega = 1
%                  'sgs'  symmetric Gauss-Seidel (forward pre, backward post)
%                  'ilu'  symmetric ILU(0) (LU pre, (LU)' post)
%   opt.npre, opt.npost : sweeps;  opt.cycle : 'V' or 'W'
%   opt.coarse   : 'redisc' (IFISS) or 'galerkin' (P'*A*P)
%   opt.ncycles  : cycles per preconditioner application (1 or 2)
nc = S.nc; x = S.x; y = S.y;
Ax = S.Ast(1:S.nu, 1:S.nu);
lev(nc).A = Ax;
lev(nc).P = mg_prolong(2^nc, 2^nc, x, y);                    % IFISS
xn = x; yn = y;
for l = nc-1:-1:2
   xn = xn(1:2:end); yn = yn(1:2:end);
   if strcmp(opt.coarse, 'galerkin')
      lev(l).A = lev(l+1).P' * lev(l+1).A * lev(l+1).P;
   else
      lev(l).A = mg_diff_setup(xn, yn);                        % IFISS
   end
   lev(l).P = mg_prolong(2^l, 2^l, xn, yn);
end
for l = 3:nc                                                    % smoothers
   A = lev(l).A; n = size(A,1); d = full(diag(A));
   switch opt.smoother
      case 'jac',  w = 8/9; lev(l).pre = @(r) w*r./d; lev(l).post = lev(l).pre;
      case 'jac1', lev(l).pre = @(r) r./d; lev(l).post = lev(l).pre;
      case 'sgs',  Lw = tril(A); Up = triu(A);
                   lev(l).pre = @(r) Lw\r; lev(l).post = @(r) Up\r;
      case 'ilu',  [Li, Ui] = ilu(A, struct('type','nofill'));
                   lev(l).pre = @(r) Ui\(Li\r); lev(l).post = @(r) Li'\(Ui'\r);
   end
end
mg.lev = lev; mg.nc = nc; mg.npre = opt.npre; mg.npost = opt.npost;
mg.cycle = opt.cycle; mg.ncycles = opt.ncycles; mg.A = Ax; mg.nu = S.nu;
end
