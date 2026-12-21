%FIG_BASIN Global attraction of the endemic equilibrium at the fitted rho > 0 (Fig_basin_EE).
clear; [pf, th] = fitted_params();
tt = linspace(0,52,5201); tt(end) = []; Mbar = mean(dengue_season(tt, pf));
p = pf; p.Mamp = 0; p.K = pf.K*(1+Mbar);           % autonomous model at the season-averaged habitat
[E, ir] = dengue_ee(p);  xe = E(:,1);
fprintf('R0 = %.3f, endemic equilibria found: %d, i_hs* = %.3g\n', dengue_R0(p), numel(ir), xe(6));
rng(7); cols = plasma_like(8); worst = 0;
opts = odeset('RelTol',1e-9,'AbsTol',1e-13);
fig = figure('Color','w','Units','centimeters','Position',[2 2 20 8.5]);
axA = subplot(1,2,1); hold(axA,'on'); axB = subplot(1,2,2); hold(axB,'on');
tq = [0 logspace(-1, log10(2e4), 600)];
for k = 1:8
    sh = 0.005 + 0.595*rand;  inf0 = 10^(-6 + 4.5*rand);  sw = 0.2*rand;
    hum = [sh sw 0 inf0/3 inf0/3 inf0/3 0 0];  hum(8) = max(1 - sum(hum), 0);  hum = hum/sum(hum);
    x0 = [hum, xe(9)*(0.5+rand), xe(10)*(0.5+rand), 10^(-5 + 4.5*rand), 0, 0]';
    sol = ode15s(@(t,x) dengue_rhs(t,x,p), [0 2e4], x0, opts);
    Y = deval(sol, min(tq, sol.x(end)));   % clip: logspace can overshoot 2e4 by rounding
    loglog(axA, tq(2:end), max(Y(6,2:end), 1e-12), 'Color', cols(k,:), 'LineWidth', 1);
    plot3(axB, Y(1,:), Y(6,:), Y(11,:), 'Color', cols(k,:), 'LineWidth', 0.9);
    plot3(axB, Y(1,1), Y(6,1), Y(11,1), 'o', 'MarkerFaceColor', cols(k,:), 'MarkerEdgeColor','none', 'MarkerSize', 4);
    idx = [1 2 4 5 6 7 8 9 10 11];
    worst = max(worst, max(abs(sol.y(idx,end) - xe(idx)) ./ abs(xe(idx))));
end
set(axA,'XScale','log','YScale','log'); yline(axA, xe(6), 'k--');
xlabel(axA,'time (weeks)'); ylabel(axA,'i_{hs}(t)'); title(axA,'A','HorizontalAlignment','left');
plot3(axB, xe(1), xe(6), xe(11), 'ko', 'MarkerFaceColor','k', 'MarkerSize', 6);
xlabel(axB,'s_h'); ylabel(axB,'i_{hs}'); zlabel(axB,'i_d'); title(axB,'B'); grid(axB,'on'); view(axB,-60,20);
fprintf('Worst relative deviation from E* at t = 2e4 weeks: %.2g\n', worst);
exportgraphics(fig,'Fig_basin_EE.pdf','ContentType','vector'); exportgraphics(fig,'Fig_basin_EE.png','Resolution',300);

function c = plasma_like(n)
c = interp1([0 0.5 1], [0.05 0.03 0.53; 0.80 0.28 0.47; 0.99 0.75 0.15], linspace(0, 0.9, n));
end
