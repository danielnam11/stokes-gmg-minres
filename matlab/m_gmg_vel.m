function z = m_gmg_vel(r, aparams)
%M_GMG_VEL  velocity block of P for est_minres: one GMG solve per component.
mg = aparams.mg; nu = mg.nu;
z = [gmg_apply(mg, r(1:nu)); gmg_apply(mg, r(nu+1:2*nu))];
end
