%RUN_OVERNIGHT  All results in one run.
%   Part A (Results 1 + 3): default GMG on every level -> iterations, times,
%          direct baseline, rho/alpha0/alpha1, sigma0/sigma1, Ritz a,b,c,d.
%   Part B (Results 2): multigrid options on one large grid.
%   Results are saved after every level, so a crash or out-of-memory loses nothing.
%   Run:  matlab -batch "run_overnight"   (or just run_overnight in MATLAB)

levelsA   = 4:11;     % stops by itself at the first level that runs out of memory
direct_N  = 7e5;      % try the direct solve up to this many unknowns
sigma_lev = 7;        % dense sigma0/sigma1 only up to this level
levelB    = 9;        % grid for the options study (N ~ 0.6 million)
levelC    = 6;        % grid for the streamline / pressure picture
tol = 1e-6;
base = struct('smoother','jac','npre',1,'npost',1,'cycle','V','coarse','redisc','ncycles',1);
diary('overnight_log.txt');

%% Part A: scaling + constants vs h
A = struct('level',{},'h',{},'N',{},'its',{},'tsetup',{},'tsolve',{},'tdirect',{}, ...
           'rho',{},'a0',{},'a1',{},'s0',{},'s1',{},'g2',{},'G2',{},'a',{},'b',{},'c',{},'d',{});
for nc = levelsA
   try
      t0 = tic; S = cavity_system(nc); tasm = toc(t0);
      R = solve_gmg_minres(S, base, tol);
      [a0, a1, rho] = mg_constants(R.mg);
      td = NaN;
      if S.N <= direct_N
         try
            K = [S.Ast, S.Bst', zeros(2*S.nu,1); S.Bst, sparse(S.np,S.np), ones(S.np,1)/S.np; ...
                 zeros(1,2*S.nu), ones(1,S.np)/S.np, 0];
            t1 = tic; xd = K \ [S.fst; S.gst; 0]; td = toc(t1); clear K xd
         catch, td = Inf; end                        % Inf = direct solve ran out of memory
      end
      s0 = NaN; s1 = NaN; g2 = NaN; G2 = NaN;
      if nc <= sigma_lev, [s0, s1, g2, G2] = sigma_constants(S); end
      A(end+1) = struct('level',nc,'h',S.h,'N',S.N,'its',R.its,'tsetup',R.tsetup, ...
         'tsolve',R.tsolve,'tdirect',td,'rho',rho,'a0',a0,'a1',a1,'s0',s0,'s1',s1, ...
         'g2',g2,'G2',G2,'a',R.a,'b',R.b,'c',R.c,'d',R.d);
      save('results_A.mat', 'A');
      fprintf('level %d  N=%d  its=%d  setup=%.2f  solve=%.2f  direct=%.2f  rho=%.3f  (assembly %.1fs)\n', ...
              nc, S.N, R.its, R.tsetup, R.tsolve, td, rho, tasm);
      clear S R
   catch err
      fprintf('level %d stopped: %s\n', nc, err.message); break
   end
end

%% Part B: multigrid options on one large grid
names = {'V(1,1) damped Jacobi', 'V(1,1) Jacobi omega=1', 'V(1,1) sym. Gauss-Seidel', ...
         'V(1,1) sym. ILU(0)', 'V(2,2) damped Jacobi', 'W(1,1) damped Jacobi', '2 x V(1,1) damped Jacobi'};
opts  = {base, setfield(base,'smoother','jac1'), setfield(base,'smoother','sgs'), ...
         setfield(base,'smoother','ilu'), setfield(setfield(base,'npre',2),'npost',2), ...
         setfield(base,'cycle','W'), setfield(base,'ncycles',2)};
B = struct('option',{},'rho',{},'its',{},'time',{});
S = cavity_system(levelB);
for i = 1:numel(opts)
   try
      R = solve_gmg_minres(S, opts{i}, tol);
      [~, ~, rho] = mg_constants(R.mg);
      B(end+1) = struct('option',names{i},'rho',rho,'its',R.its,'time',R.tsetup + R.tsolve);
      save('results_B.mat', 'B');
      fprintf('%-28s rho=%.3f  its=%d  time=%.2f\n', names{i}, rho, R.its, R.tsetup + R.tsolve);
   catch err
      fprintf('%s failed: %s\n', names{i}, err.message);
   end
end
%% Part C: flow picture (IFISS flowplot of the MINRES solution)
flow_figure(levelC);
diary off
