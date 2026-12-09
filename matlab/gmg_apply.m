function z = gmg_apply(mg, r)
%GMG_APPLY  z = Ahat^{-1} r: mg.ncycles cycles for one velocity component.
z = gmg_cycle(mg, r);
for k = 2:mg.ncycles, z = z + gmg_cycle(mg, r - mg.A*z); end
end
