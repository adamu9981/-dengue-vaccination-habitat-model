function [tt, A, Mv] = dengue_vector_orbit(p, years)
%DENGUE_VECTOR_ORBIT Periodic disease-free vector orbit (a*(t), m*(t)) on [0, per].
if nargin < 2, years = 30; end
RD = p.al*p.tau/((p.al+p.muA)*p.muD);
y0 = [p.K*(1-1/RD); p.al*p.K*(1-1/RD)/p.muD];
f  = @(t,y) [p.tau*y(2)*(1 - y(1)/(p.K*(1+dengue_season(t,p)))) - (p.al+p.muA)*y(1); ...
             p.al*y(1) - p.muD*y(2)];
opts = odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',0.5);
[~, Y] = ode15s(f, [0 years*p.per], y0, opts);
tt = linspace(0, p.per, 2001)';
[~, Y] = ode15s(f, tt, Y(end,:)', opts);
A = Y(:,1);  Mv = Y(:,2);
end
