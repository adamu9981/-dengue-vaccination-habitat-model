%FIG_BIFURCATION Direction of the bifurcation (Fig_bifurcation_revised).
% (A) endemic equilibria vs R0 for the fitted parameters (eps = 0.01) and a
%     backward example; (B) region of (rho, omega_V) with backward bifurcation.
clear; [pf, th] = fitted_params();
FIT  = pf; FIT.Mamp = 0; FIT.eps = 0.01;                          % autonomous, with vaccination
BACK = FIT; BACK.eps = 0.05; BACK.oV = 0.9; BACK.oR = 0.1; BACK.rho = 0.05;
Rs = linspace(0.6, 2.0, 57);
fig = figure('Color','w','Units','centimeters','Position',[2 2 19 7.5]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; hold on;
sets = {FIT, BACK}; cols = [0.12 0.37 0.66; 0.75 0.22 0.17];
for s = 1:2
    p0 = sets{s}; R00 = dengue_R0(p0);
    for R = Rs
        q = p0; q.phD = p0.phD*R/R00;
        E = dengue_ee(q, 2500);
        for j = 1:size(E,2)
            x = [E(:,j); 0; 0]; J = numjac11(q, x);
            if max(real(eig(J))) < 0
                plot(R, E(6,j), '.', 'Color', cols(s,:), 'MarkerSize', 8);
            else
                plot(R, E(6,j), 'o', 'Color', cols(s,:), 'MarkerSize', 3);
            end
        end
    end
end
set(gca,'YScale','log'); xline(1,':'); xlabel('R_0'); ylabel('i_{hs}^* (fraction, log scale)');
title('A  Endemic equilibria','HorizontalAlignment','left','FontWeight','normal'); box off;
hl = [plot(nan,nan,'.','Color',cols(1,:),'MarkerSize',12), plot(nan,nan,'.','Color',cols(2,:),'MarkerSize',12), ...
      plot(nan,nan,'o','Color',cols(2,:),'MarkerSize',3)];
legend(hl, {'fitted, \epsilon = 0.01 (forward)', 'high-efficacy vaccine, short cross-protection', 'unstable'}, ...
       'Box','off','Location','southeast','FontSize',7);
% (B) backward region, omega_R at its fitted value
nexttile; hold on;
rhos = logspace(-3.6, -1.3, 60); oVs = linspace(0.4, 0.98, 50); epsv = logspace(-5, 0, 100);
Z = zeros(numel(oVs), numel(rhos));
for i = 1:numel(oVs)
    for j = 1:numel(rhos)
        q = pf; q.oV = oVs(i); q.rho = rhos(j);
        for e = epsv
            q.eps = e;
            if dengue_bif_sign(q) > 0, Z(i,j) = 1; break; end
        end
    end
end
contourf(rhos, oVs, Z, [0.5 0.5], 'LineStyle','none'); colormap(gca, [1 1 1; 0.91 0.71 0.68]); caxis([0 1]);
nec = zeros(size(rhos));
for j = 1:numel(rhos), q = pf; q.rho = rhos(j); [~, k] = dengue_bif_sign(q); nec(j) = 2 - k*(2 - pf.oR); end
plot(rhos, nec, '-', 'Color', cols(2,:), 'LineWidth', 1.2);
xline(pf.rho, ':'); text(pf.rho*1.07, 0.955, 'fitted \rho', 'FontSize', 7);
text(0.01, 0.85, 'backward', 'Color', [0.56 0.17 0.13]); text(2.8e-4, 0.45, 'forward', 'Color', [0.3 0.3 0.3]);
set(gca,'XScale','log'); ylim([0.4 0.98]); xlim([min(rhos) max(rhos)]);
xlabel('waning rate \rho (wk^{-1})'); ylabel('vaccine efficacy \omega_V');
title('B  Backward region (\omega_R fixed)','HorizontalAlignment','left','FontWeight','normal'); box off;
exportgraphics(fig,'Fig_bifurcation_revised.pdf','ContentType','vector'); exportgraphics(fig,'Fig_bifurcation_revised.png','Resolution',300);

function J = numjac11(p, x)
% Jacobian of the 11 dynamic states (central differences)
h = 1e-7; J = zeros(11);
for k = 1:11
    e = zeros(13,1); e(k) = h;
    fp = dengue_rhs(0, x+e, p); fm = dengue_rhs(0, x-e, p);
    J(:,k) = (fp(1:11) - fm(1:11))/(2*h);
end
end
