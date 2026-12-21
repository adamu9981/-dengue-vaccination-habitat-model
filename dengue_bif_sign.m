function [s, k, Q, Lhat] = dengue_bif_sign(p)
%DENGUE_BIF_SIGN Sign of the bifurcation coefficient a (Theorem 3.4).
% s > 0: backward bifurcation; s < 0: forward.  s = Lhat*Q - muh*p1*p6.
mu = p.muh; e = p.eps;
p1 = e+mu; p2 = p.g+mu; p3 = p.th+mu; p4 = p.psi+mu; p5 = p.phi+mu; p7 = p.rho+mu;
p6 = mu + (1-p.oV)*e;  u = 1-p.oV;
Th  = p.th*p.xi*(1-p.nu) + (1-p.xi)*p3;
Lam = p.psi*Th*(p.sig*p.phi + (1-p.sig)*p5) + p.nu*p.xi*p.th*p4*p5;
piER = p.g*Lam/(p2*p3*p4*p5);
k = p.rho*piER/p7;
Q = -mu^2*(1-k*(1-p.oR)) + u*mu*(k*(2-p.oR)-(2-p.oV))*e - u^2*(1-k)*e^2;
[R0, mstar] = dengue_R0(p);
Lhat = (p.phD/R0)*p.bH*mstar;
s = Lhat*Q - mu*p1*p6;
end
