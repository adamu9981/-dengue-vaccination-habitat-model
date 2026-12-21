function dx = dengue_rhs(t, x, p)
%DENGUE_RHS Revised normalised model, Eq. (2) of the revised manuscript.
% x = [sh sw sv eh iha ihs h r a m id  Csym  Hadm]
%  Csym: cumulative symptomatic incidence (fraction of N_H)
%  Hadm: cumulative hospital admissions (fraction of N_H)
sh=x(1); sw=x(2); sv=x(3); eh=x(4); iha=x(5); ihs=x(6); h=x(7); r=x(8);
a=x(9); m=x(10); id=x(11);
K   = p.K * (1 + dengue_season(t, p));
lam = p.phD * p.bH * m * id;
mu  = p.muh;  e = p.eps;
dx = zeros(13,1);
dx(1)  = mu - lam*sh - (e+mu)*sh;
dx(2)  = p.rho*r - (1-p.oR)*lam*sw - (e+mu)*sw;
dx(3)  = e*(sh+sw) - (1-p.oV)*lam*sv - mu*sv;
dx(4)  = lam*(sh + (1-p.oR)*sw + (1-p.oV)*sv) - (p.g+mu)*eh;
dx(5)  = p.xi*p.g*eh - (p.th+mu)*iha;
dx(6)  = (1-p.xi)*p.g*eh + (1-p.nu)*p.th*iha - (p.psi+mu)*ihs;
dx(7)  = p.sig*p.psi*ihs - (p.phi+mu)*h;
dx(8)  = p.nu*p.th*iha + (1-p.sig)*p.psi*ihs + p.phi*h - (p.rho+mu)*r;
dx(9)  = p.tau*m*(1 - a/K) - (p.al+p.muA)*a;
dx(10) = p.al*a - p.muD*m;
dx(11) = p.phD*p.bD*(iha+ihs)*(1-id) - (p.al*a/m)*id;
dx(12) = (1-p.xi)*p.g*eh + (1-p.nu)*p.th*iha;   % new symptomatic cases
dx(13) = p.sig*p.psi*ihs;                       % hospital admissions
end
