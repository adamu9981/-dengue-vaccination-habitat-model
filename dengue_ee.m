function [E, iroots] = dengue_ee(p, n)
%DENGUE_EE Endemic equilibria of the autonomous model (K = p.K constant).
% Equilibria are parametrised by i_d; they are the roots of T(i_d) = 1,
% where T is the sum of the human fractions (Section 4.2 of the paper).
% Returns E (11 x nroots, states s_h..i_d) and the roots i_d.
if nargin < 2, n = 4000; end
ids = [logspace(-9, -1, n), linspace(0.1, 0.999, n)];
Tm1 = arrayfun(@(i) total(i) - 1, ids);
k = find(sign(Tm1(1:end-1)) ~= sign(Tm1(2:end)));
iroots = zeros(1, numel(k));  E = zeros(11, numel(k));
for j = 1:numel(k)
    iroots(j) = fzero(@(i) total(i) - 1, [ids(k(j)) ids(k(j)+1)]);
    [~, E(:,j)] = total(iroots(j));
end
    function [T, x] = total(i)
        mu = p.muh; e = p.eps; p1 = e+mu; p2 = p.g+mu; p3 = p.th+mu; p4 = p.psi+mu;
        p5 = p.phi+mu; p7 = p.rho+mu;
        [~, mst, RD] = dengue_R0(p);
        G   = p.g*(p.xi*((1-p.nu)*p.th + p4) + (1-p.xi)*p3)/(p3*p4);
        lam = p.phD*p.bH*mst*i;
        eh  = p.muD*i/(p.phD*p.bD*G*(1-i));
        iha = p.xi*p.g*eh/p3;
        ihs = p.g*(p.th*p.xi*(1-p.nu) + (1-p.xi)*p3)*eh/(p3*p4);
        h   = p.sig*p.psi*ihs/p5;
        r   = (p.nu*p.th*iha + (1-p.sig)*p.psi*ihs + p.phi*h)/p7;
        sh  = mu/(lam + p1);
        sw  = p.rho*r/((1-p.oR)*lam + p1);
        sv  = e*(sh + sw)/((1-p.oV)*lam + mu);
        x   = [sh; sw; sv; eh; iha; ihs; h; r; p.K*(1-1/RD); mst; i];
        T   = sum(x(1:8));
    end
end
