%PLOT_RESULTS  Tables for Results 1-2 and the figure for Results 3, from the overnight run.
load results_A.mat A
fprintf('\nResults 1\nlevel        N  its  setup(s)  solve(s)  direct(s)\n');
for r = A, fprintf('%5d %8d %4d %9.2f %9.2f %10.2f\n', r.level, r.N, r.its, r.tsetup, r.tsolve, r.tdirect); end
if exist('results_B.mat', 'file')
   load results_B.mat B
   fprintf('\nResults 2\n');
   for r = B, fprintf('%-28s rho=%.3f  its=%d  time=%.2f\n', r.option, r.rho, r.its, r.time); end
end
h = [A.h];
figure('Position', [100 100 900 340]);
subplot(1,2,1);
semilogx(h, [A.rho], 'o-', h, [A.a0], 's-', h, [A.a1], '^-', h, [A.s0], 'd-', h, [A.s1], 'v-', 'LineWidth', 1.2);
ylim([0 1.4]);
set(gca, 'XDir', 'reverse'); grid on; xlabel('h');
legend('\rho', '\alpha_0', '\alpha_1', '\sigma_0', '\sigma_1', 'Location', 'best'); title('Constants');
subplot(1,2,2);
semilogx(h, -[A.a], 'o-', h, -[A.b], 's-', h, [A.c], '^-', h, [A.d], 'v-', 'LineWidth', 1.4);
set(gca, 'XDir', 'reverse'); grid on; xlabel('h');
legend('-a', '-b', 'c', 'd', 'Location', 'best'); title('Ritz estimates of \lambda(P^{-1}K)');
exportgraphics(gcf, 'results3.pdf');

h = [A.h]; its = [A.its]; tg = [A.tsetup] + [A.tsolve]; td = [A.tdirect];
td(~isfinite(td)) = NaN;                       % hide the out-of-memory point
figure('Position', [100 100 900 340]);
subplot(1,2,1);
semilogx(h, its, 'o-', 'LineWidth', 1.2); set(gca, 'XDir', 'reverse');
ylim([0 60]); grid on; xlabel('h'); ylabel('MINRES iterations');
subplot(1,2,2);
loglog(h, tg, 'o-', h, td, 's-', 'LineWidth', 1.2); set(gca, 'XDir', 'reverse');
grid on; xlabel('h'); ylabel('time (s)'); legend('GMG-MINRES', 'direct', 'Location', 'northwest');
exportgraphics(gcf, 'results1.pdf');
