%FIG_PRCC LHS-PRCC sensitivity analysis (Fig_PRCC and Fig_PRCC_scatter).
% 18 parameters, +/-20% around the fitted values, N samples, seasonal model
% from the fitted state for 260 weeks. Needs the Statistics and Machine
% Learning Toolbox (lhsdesign, tiedrank, tcdf). Runtime: about 15-30 min for N = 800, about half that for N = 400.
clear; [pf, th] = fitted_params(); rng(11);
N = 800;            % paper value; N = 400 halves the run time and gives near-identical rankings
names = {'phD','bH','bD','muD','al','tau','muA','K','Mamp','g','xi','th','nu','psi','sig','phi','rho','oR'};
labs  = {'\phi_D','\beta_H','\beta_D','\mu_D','\alpha','\tau','\mu_A','K_0','M_{amp}','\gamma','\xi','\theta', ...
         '\nu','\psi','\sigma','\varphi','\rho','\omega_R'};
HOR = [13 26 52 104 260];
base = cellfun(@(n) pf.(n), names);
X = base .* (0.8 + 0.4*lhsdesign(N, numel(names)));
Y = nan(N, numel(HOR) + 2);                       % infected at HOR, cumulative incidence, R0
opts = odeset('RelTol',1e-7,'AbsTol',1e-11,'NonNegative',1:13);
for s = 1:N
    p = pf; for k = 1:numel(names), p.(names{k}) = X(s,k); end
    try
        x0 = dengue_initial(p, th(9), th(7), th(8));
        [~, Z] = ode15s(@(t,x) dengue_rhs(t,x,p), [0 HOR], x0, opts);
        Z = Z(2:end,:);
        Y(s,:) = [((Z(:,4)+Z(:,5)+Z(:,6)+Z(:,7))*p.NH)', Z(end,12)*p.NH, real(dengue_R0(p))];
    catch
    end
    if mod(s,50) == 0, fprintf('%d of %d samples\n', s, N); end
end
ok = all(isfinite(Y), 2); X = X(ok,:); Y = Y(ok,:); fprintf('valid samples: %d\n', sum(ok));
outs = {'infected 13 wk','infected 26 wk','infected 52 wk','infected 104 wk','infected 260 wk','cumulative 260 wk','R_0'};
V = zeros(numel(names), numel(outs)); P = V;
for c = 1:numel(outs), [V(:,c), P(:,c)] = prcc_calc(X, Y(:,c)); end
[rC, ~, RX, RY] = prcc_calc(X, Y(:,6));
[~, ord] = sort(abs(V(:,6)), 'descend');
save prcc_result.mat X Y V P names outs ord
% ---- heatmap
fig = figure('Color','w','Units','centimeters','Position',[2 2 17 17]);
imagesc(V(ord,:)); colormap(rdbu_map(256,-1,0,1)); caxis([-1 1]); cb = colorbar; cb.Label.String = 'PRCC';
for i = 1:numel(ord), for c = 1:numel(outs)
    v = V(ord(i),c); s = sprintf('%.2f', v); if P(ord(i),c) >= 0.05, s = [s ' ns']; end
    text(c, i, s, 'HorizontalAlignment','center', 'FontSize', 7, 'Color', (abs(v) > 0.6)*[1 1 1]);
end, end
set(gca,'YTick',1:numel(ord),'YTickLabel',labs(ord),'XTick',1:numel(outs),'XTickLabel',outs, ...
        'XAxisLocation','top','FontSize',8,'TickLength',[0 0]);
xtickangle(30); hold on; xline(5.5,'Color',[0.5 0.5 0.5]); xline(6.5,'k','LineWidth',1.2);
exportgraphics(fig,'Fig_PRCC.pdf','ContentType','vector'); exportgraphics(fig,'Fig_PRCC.png','Resolution',300);
% ---- scatter of rank residuals, top 8 for cumulative incidence
fig2 = figure('Color','w','Units','centimeters','Position',[2 2 21 10.5]);
t2 = tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
for m = 1:8
    j = ord(m); nexttile; plot(RX(:,j), RY(:,j), '.', 'Color', [0.45 0.62 0.82], 'MarkerSize', 4); hold on;
    b = polyfit(RX(:,j), RY(:,j), 1); xx = [min(RX(:,j)) max(RX(:,j))];
    plot(xx, polyval(b, xx), '-', 'Color', [0.75 0.22 0.17], 'LineWidth', 1.4);
    title(sprintf('%s  (PRCC %.2f)', labs{j}, rC(j)), 'FontWeight','normal'); set(gca,'XTick',[],'YTick',[]); box off;
end
xlabel(t2,'rank residual of parameter'); ylabel(t2,'rank residual of cumulative incidence');
exportgraphics(fig2,'Fig_PRCC_scatter.pdf','ContentType','vector'); exportgraphics(fig2,'Fig_PRCC_scatter.png','Resolution',300);
