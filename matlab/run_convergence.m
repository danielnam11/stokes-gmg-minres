%RUN_CONVERGENCE  MINRES convergence curves for every mesh level (professor's feedback, item 5).
%   One curve per level: relative P^{-1}-norm residual against MINRES iteration, with the
%   default preconditioner (one V(1,1) cycle, damped Jacobi 8/9, re-discretized coarse
%   matrices, lumped Q_L). The coarsest multigrid grid is always level 2, so level l uses
%   l-1 grids: the curves cover different meshes and different numbers of grids.
%   Needs the updated solve_gmg_minres.m (returns R.resvec).
%   Run:  matlab -batch "run_convergence"   (after setpath in the IFISS folder)
%   Output: convergence.pdf, results_conv.mat

levels = 4:10;          % drop 10 if memory is tight (level 10 took about 33 s before)
tol    = 1e-6;
base   = struct('smoother','jac','npre',1,'npost',1,'cycle','V','coarse','redisc','ncycles',1);

C = struct('level',{},'N',{},'grids',{},'its',{},'resvec',{});
for nc = levels
   try
      S = cavity_system(nc);
      R = solve_gmg_minres(S, base, tol);
      C(end+1) = struct('level',nc,'N',S.N,'grids',nc-1,'its',R.its,'resvec',R.resvec); %#ok<SAGROW>
      save('results_conv.mat','C');                 % keep what is done if a level fails
      fprintf('level %2d  N = %8d  grids = %d  its = %d\n', nc, S.N, nc-1, R.its);
      clear S R
   catch err
      fprintf('level %d stopped: %s\n', nc, err.message); break
   end
end

%% plot
fig = figure('Units','centimeters','Position',[2 2 14 9]);
cols = parula(numel(C) + 1);
hold on
for i = 1:numel(C)
   semilogy(0:C(i).its, C(i).resvec, '-', 'Color', cols(i,:), 'LineWidth', 1.2, ...
      'DisplayName', sprintf('\\ell = %d,  N = %d,  %d grids', C(i).level, C(i).N, C(i).grids));
end
yline(tol, 'k--', 'HandleVisibility', 'off');
set(gca, 'YScale', 'log', 'FontSize', 10); grid on; box on
xlabel('MINRES iteration k');
ylabel('relative residual  ||r_k||_{P^{-1}} / ||r_0||_{P^{-1}}');
ylim([tol/10 2]);
legend('Location', 'southwest', 'FontSize', 8);
hold off
if exist('exportgraphics', 'file')
   exportgraphics(fig, 'convergence.pdf', 'ContentType', 'vector');
else
   set(fig, 'PaperPositionMode', 'auto'); print(fig, '-dpdf', '-bestfit', 'convergence.pdf');
end
