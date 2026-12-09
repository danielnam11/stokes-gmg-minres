function x = gmg_cycle(mg, f, l)
%GMG_CYCLE  One V- or W-cycle for A_l x = f from x = 0 (structure of IFISS mg_iter).
if nargin < 3, l = mg.nc; end
L = mg.lev(l);
if l == 2, x = L.A \ f; return, end                  % coarsest grid: exact
x = zeros(size(f));
for k = 1:mg.npre,  x = x + L.pre(f - L.A*x);  end   % pre-smooth
rc = L.P' * (f - L.A*x);                              % restrict
ec = gmg_cycle(mg, rc, l-1);                          % coarse correction
if strcmp(mg.cycle, 'W') && l-1 > 2                   % W: second coarse cycle
   ec = ec + gmg_cycle(mg, rc - mg.lev(l-1).A*ec, l-1);
end
x = x + L.P * ec;                                     % prolong and correct
for k = 1:mg.npost, x = x + L.post(f - L.A*x); end   % post-smooth
end
