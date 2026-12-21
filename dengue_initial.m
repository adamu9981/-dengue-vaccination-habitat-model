function x0 = dengue_initial(p, sh0, eh0, id0)
%DENGUE_INITIAL Initial state at week 0.
% Vector on its periodic disease-free orbit; infectious classes in local
% quasi-steady ratio to eh0; s_w in quasi-equilibrium with r (assumption,
% state it in the Methods); no one vaccinated (2024).
[~, A, Mv] = dengue_vector_orbit(p, 3);   % 3 seasons suffice: adults relax in ~5 weeks
a0 = A(1); m0 = Mv(1);
mu = p.muh; p1 = p.eps+mu; p3 = p.th+mu; p4 = p.psi+mu; p5 = p.phi+mu;
iha0 = p.xi*p.g*eh0/p3;
ihs0 = p.g*(p.th*p.xi*(1-p.nu) + (1-p.xi)*p3)*eh0/(p3*p4);
h0   = p.sig*p.psi*ihs0/p5;
lam0 = p.phD*p.bH*m0*id0;
q    = p.rho/((1-p.oR)*lam0 + p1);
rest = 1 - sh0 - eh0 - iha0 - ihs0 - h0;
r0   = rest/(1+q);  sw0 = q*r0;
x0 = [sh0; sw0; 0; eh0; iha0; ihs0; h0; r0; a0; m0; id0; 0; 0];
end
