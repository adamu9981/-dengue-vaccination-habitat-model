function out = dengue_simulate(p, x0, weeks)
%DENGUE_SIMULATE Weekly reported symptomatic cases, admissions, final state.
if nargin < 3, weeks = 52; end
opts = odeset('RelTol',1e-8,'AbsTol',1e-11,'NonNegative',1:13);
tt = (0:0.1:weeks)';
[~, Xf] = ode15s(@(t,x) dengue_rhs(t,x,p), tt, x0, opts);
out.foi_mean = mean(p.phD*p.bH*Xf(:,10).*Xf(:,11));   % season-averaged force of infection
X  = Xf(1:10:end,:);  tt = tt(1:10:end);
out.t        = tt(2:end);
out.symp     = diff(X(:,12))*p.NH;          % true symptomatic cases per week
out.reported = p.prep*out.symp;              % expected reported cases per week
out.hosp     = diff(X(:,13))*p.NH;          % hospital admissions per week
out.X        = X;
out.covered  = X(end,3);                     % share of N_H in S_V at end
end
