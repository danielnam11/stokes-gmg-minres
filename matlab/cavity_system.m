function S = cavity_system(nc)
%CAVITY_SYSTEM  Q2-Q1 regularised lid-driven cavity assembled by IFISS.
%   nc = IFISS grid parameter (2^nc x 2^nc velocity-node grid, h = 2^(1-nc)).
%   Runs IFISS's square_stokes in batch mode, then flowbc.
global GMG_HERE
GMG_HERE = pwd;   % IFISS changes folder; come back at the end (global: square_stokes clears locals)
% regularised lid u = 1 - x^4 (Elman et al. Example 3.1.3), as IFISS stokes_testproblem does
gohome
copyfile(fullfile('stokes_flow','test_problems','regcavity_flow.m'), fullfile('stokes_flow','specific_flow.m'));
copyfile(fullfile('stokes_flow','test_problems','zero_bc.m'), fullfile('stokes_flow','stream_bc.m'));   % streamline boundary data
clear specific_flow stream_bc
global BATCH FID
ansfile = [tempname '.txt'];
fid = fopen(ansfile, 'w');
fprintf(fid, '%d  %% grid parameter\n1  %% uniform grid\n3  %% Q2-Q1\n', nc);
fclose(fid);
BATCH = 1; FID = fopen(ansfile, 'r');
evalc('square_stokes');            % IFISS: cavity grid + Q2-Q1 matrices
global BATCH FID GMG_HERE          %#ok<REDEFGI> (square_stokes clears variables)
fclose(FID); BATCH = 0;
gohome; cd datafiles
L = load('square_stokes_nobc.mat');
[Ast, Bst, fst, gst] = flowbc(L.A, L.B, L.f, L.g, L.xy, L.bound);
S.Ast = Ast; S.Bst = Bst; S.fst = fst; S.gst = gst; S.Q = L.Q;
S.x = L.x(:); S.y = L.y(:);
S.nc = round(log2(numel(S.x) - 1)); S.h = 2^(1 - S.nc);
S.nu = size(Ast,1)/2; S.np = numel(gst); S.N = 2*S.nu + S.np;
cd(GMG_HERE)
end
