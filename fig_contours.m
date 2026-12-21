%FIG_CONTOURS Contours of the autonomous R0 at the season-averaged habitat (Fig_contours).
clear; [pf, th] = fitted_params(); P = pf;
tt = linspace(0,52,5201); tt(end) = []; P.K = pf.K*(1 + mean(dengue_season(tt, pf)));
fprintf('R0 at fitted values = %.3f\n', dengue_R0(P));
panels = {'eps',[0 0.05],'vaccination rate \epsilon (wk^{-1})','oV',[0 1],'vaccine efficacy \omega_V','(a)';
          'th',[0.4 2.5],'exit rate from I_{HA}, \theta (wk^{-1})','xi',[0.1 0.95],'asymptomatic proportion \xi','(b)';
          'psi',[0.5 3.0],'exit rate from I_{HS}, \psi (wk^{-1})','sig',[0 0.2],'hospitalised proportion \sigma','(c)';
          'tau',[0.3 30],'egg-laying rate \tau (wk^{-1})','al',[0.02 1.5],'maturation rate \alpha (wk^{-1})','(d)'};
LEV = [linspace(0,1,11), linspace(1.1,2.6,16)];
fig = figure('Color','w','Units','centimeters','Position',[2 2 19 15.5]);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for k = 1:4
    [px, rx, lx, py, ry, ly, lab] = panels{k,:};
    xs = linspace(rx(1), rx(2), 121); ys = linspace(ry(1), ry(2), 121); Z = zeros(numel(ys), numel(xs));
    for i = 1:numel(ys)
        for j = 1:numel(xs)
            q = P; q.(px) = xs(j); q.(py) = ys(i);
            [R0, ~, RD] = dengue_R0(q);
            if RD > 1, Z(i,j) = real(R0); else, Z(i,j) = 0; end
        end
    end
    ax = nexttile; contourf(xs, ys, Z, LEV, 'LineStyle','none'); hold on;
    contour(xs, ys, Z, [1 1], 'k', 'LineWidth', 1.6);
    plot(P.(px), P.(py), 'kp', 'MarkerFaceColor','k', 'MarkerSize', 9);
    colormap(ax, rdbu_map(256, 0, 1, 2.6)); caxis(ax, [0 2.6]);
    xlabel(lx); ylabel(ly); title(lab, 'HorizontalAlignment','left','FontWeight','normal');
    fprintf('%s R0 range %.2f - %.2f\n', lab, min(Z(Z>0)), max(Z(:)));
end
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'R_0 (autonomous, season-averaged habitat)';
exportgraphics(fig,'Fig_contours.pdf','ContentType','vector'); exportgraphics(fig,'Fig_contours.png','Resolution',300);
