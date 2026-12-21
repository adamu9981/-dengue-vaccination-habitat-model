function R0p = dengue_periodic_R0(p, tol)
%DENGUE_PERIODIC_R0 Basic reproduction number of the seasonal model
% (Wang & Zhao 2008): the lambda for which the monodromy matrix of
% x' = (F(t)/lambda - V(t)) x over one period has spectral radius 1.
if nargin < 2, tol = 1e-5; end
[tt, A, Mv] = dengue_vector_orbit(p, 10);   % 10 seasons reach the periodic orbit
GA = griddedInterpolant(tt, A, 'pchip');  GM = griddedInterpolant(tt, Mv, 'pchip');
mu = p.muh; e = p.eps;
p1 = e+mu; p2 = p.g+mu; p3 = p.th+mu; p4 = p.psi+mu;
S0 = (mu + (1-p.oV)*e)/p1;
opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
    function r = specrad(lam)
        f = @(t,X) reshape(Jac(t,lam) * reshape(X,4,4), 16, 1);
        [~, X] = ode45(f, [0 p.per], reshape(eye(4),16,1), opts);
        r = max(abs(eig(reshape(X(end,:),4,4))));
    end
    function J = Jac(t,lam)
        tm = mod(t,p.per); a = GA(tm); m = GM(tm);
        J = [ -p2, 0, 0, p.phD*p.bH*m*S0/lam; ...
              p.xi*p.g, -p3, 0, 0; ...
              (1-p.xi)*p.g, (1-p.nu)*p.th, -p4, 0; ...
              0, p.phD*p.bD/lam, p.phD*p.bD/lam, -p.al*a/m ];
    end
% spectral radius falls monotonically in lambda: solve log(specrad) = 0 (6-10 ODE solves)
R0p = exp(fzero(@(z) log(specrad(exp(z))), log([0.01 50]), optimset('TolX', tol)));
end
