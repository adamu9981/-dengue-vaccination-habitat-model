%FIG_DFE Threshold illustration (Fig_dfe): R0 = 0.6, trajectories converge to E0.
clear; [pf, th] = fitted_params();
p = pf; p.Mamp = 0;                                 % autonomous model
p.phD = p.phD*0.6/dengue_R0(p);                     % scale biting rate to R0 = 0.6
[R0, mst, RD] = dengue_R0(p);  ast = p.K*(1-1/RD);
fprintf('R0 = %.2f, A_D* = %.0f thousand\n', R0, ast*p.NH/1e3);
rng(3); cols = parula(7);
opts = odeset('RelTol',1e-8,'AbsTol',1e-12);
fig = figure('Color','w','Units','centimeters','Position',[2 2 16 12]); hold on;
for k = 1:6
    inf0 = 0.002 + 0.028*rand;  id0 = 0.1 + 0.8*rand;
    x0 = [0.3; 0; 0; inf0/3; inf0/3; inf0/3; 0; 0.7-inf0; ...
          ast*(0.4+1.2*rand); mst*(0.4+1.2*rand); id0; 0; 0];
    [~, X] = ode15s(@(t,x) dengue_rhs(t,x,p), linspace(0,150,1500), x0, opts);
    IH = (X(:,5)+X(:,6))*p.NH/1e3;  AD = X(:,9)*p.NH/1e3;  ID = X(:,11).*X(:,10)*p.NH/1e3;
    plot3(IH, AD, ID, '-', 'Color', cols(k,:), 'LineWidth', 1.2);
    plot3(IH(1), AD(1), ID(1), 'o', 'MarkerFaceColor', cols(k,:), 'MarkerEdgeColor','none', 'MarkerSize', 5);
end
plot3(0, ast*p.NH/1e3, 0, 'ko', 'MarkerFaceColor','k', 'MarkerSize', 7);
xlabel('I_{HA}+I_{HS} (thousands)'); ylabel('A_D (thousands)'); zlabel('I_D (thousands)');
grid on; view(-58, 22); box off;
exportgraphics(fig,'Fig_dfe.pdf','ContentType','vector'); exportgraphics(fig,'Fig_dfe.png','Resolution',300);
