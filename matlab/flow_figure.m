function flow_figure(nc)
%FLOW_FIGURE  Streamlines and pressure of the GMG-MINRES solution, drawn by
%   IFISS's flowplot (same pictures as stokes_testproblem), saved to flow_cavity.pdf.
opt = struct('smoother','jac','npre',1,'npost',1,'cycle','V','coarse','redisc','ncycles',1);
S = cavity_system(nc);
R = solve_gmg_minres(S, opt, 1e-8);
here = pwd; gohome; cd datafiles
L = load('square_stokes_nobc.mat');
cd(here)
flowplot(2, R.x, L.By, L.Bx, L.A, L.xy, L.xyp, L.x, L.y, L.bound, 1, 33);   % 2 = Q2-Q1
exportgraphics(figure(33), 'flow_cavity.pdf');
fprintf('flow picture: level %d, %d MINRES iterations -> flow_cavity.pdf\n', nc, R.its);
end
