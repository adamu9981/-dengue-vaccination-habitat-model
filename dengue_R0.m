function [R0, mstar, RD] = dengue_R0(p, Kval)
%DENGUE_R0 Autonomous basic reproduction number, Eq. (5). Kval defaults to p.K.
if nargin < 2, Kval = p.K; end
mu = p.muh;  e = p.eps;
p1 = e+mu; p2 = p.g+mu; p3 = p.th+mu; p4 = p.psi+mu;
p6 = mu + (1-p.oV)*e;
RD = p.al*p.tau/((p.al+p.muA)*p.muD);
mstar = p.al*Kval*(1-1/RD)/p.muD;
br = ((1-p.nu)*p.th + p4)*p.xi + (1-p.xi)*p3;
R0 = p.phD*sqrt(p.g*mstar*p.bD*p.bH*p6*br/(p1*p2*p3*p4*p.muD));
end
