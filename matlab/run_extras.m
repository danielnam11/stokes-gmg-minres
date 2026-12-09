%RUN_EXTRAS  Fill in what run_overnight skipped, when nothing else is running:
%   sigma0, sigma1 on finer grids (sparse eigs, no dense S), and the
%   direct solve on a bigger grid. Updates results_A.mat in place.
sigma_levels  = 7:9;    % sparse: much lighter than the dense version
direct_levels = 9;      % needs > 10 GB; close everything else first
load results_A.mat A
lev = [A.level];
for nc = union(sigma_levels, direct_levels)
   i = find(lev == nc);
   if isempty(i), fprintf('level %d not in results_A.mat, skipped\n', nc); continue, end
   S = cavity_system(nc);
   if ismember(nc, sigma_levels)
      t0 = tic; [A(i).s0, A(i).s1] = sigma_eigs(S);
      fprintf('level %d  sigma0=%.4f  sigma1=%.4f  (%.0fs)\n', nc, A(i).s0, A(i).s1, toc(t0));
      save('results_A.mat', 'A');
   end
   if ismember(nc, direct_levels)
      try
         K = [S.Ast, S.Bst', zeros(2*S.nu,1); S.Bst, sparse(S.np,S.np), ones(S.np,1)/S.np; ...
              zeros(1,2*S.nu), ones(1,S.np)/S.np, 0];
         t1 = tic; xd = K \ [S.fst; S.gst; 0]; A(i).tdirect = toc(t1); clear K xd
      catch
         A(i).tdirect = Inf;                     % ran out of memory
      end
      fprintf('level %d  direct=%.2f s\n', nc, A(i).tdirect);
      save('results_A.mat', 'A');
   end
   clear S
end
