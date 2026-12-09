function z = m_lumped(r, qparams)
%M_LUMPED  pressure block of P for est_minres: z = Q_L^{-1} r.
z = r ./ qparams.qL;
end
