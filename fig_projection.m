%FIG_PROJECTION Same threshold, different futures (Fig_projection).
% Five parameter sets along the profile of rho, each refitted to 2024
% (penalised objective within 1 unit of the optimum), projected to 2026.
clear;
TH = [19.534156 44.298534 0.073682349 4.6128845 0 0.13975911 0.00088727889 0.012384322 0.29999673;   % rho = 0
      19.395085 44.872581 0.059134559 4.6579168 0.0005 0.00016534893 0.00087979932 0.013054675 0.23956289;   % rho = 0.0005
      19.170485 45.885522 0.059371437 4.7250394 0.0014515001 8.3531655e-06 0.00086438141 0.014336494 0.0020322297;   % best fit
      19.258766 45.279394 0.05590046 4.7307855 0.004 0.50373282 0.00087101022 0.013823959 0.0020019401;   % rho = 0.004
      19.294106 45.038001 0.056174493 4.6925979 0.015 0.60301434 0.00087564945 0.013551119 0.0020054495];   % rho = 0.015
labs = {'\rho = 0, \omega_R = 0.14','\rho = 0.0005, \omega_R \approx 0','best fit: \rho = 0.0015, \omega_R \approx 0', ...
        '\rho = 0.004, \omega_R = 0.50','\rho = 0.015, \omega_R = 0.60'};
cols = [0.50 0.50 0.50; 0.17 0.63 0.17; 0.12 0.37 0.66; 0.88 0.56 0.27; 0.75 0.22 0.17];
y = readmatrix('hr11_2024_weekly.csv'); y = y(:,2);
fig = figure('Color','w','Units','centimeters','Position',[2 2 19 11]); hold on;
h = gobjects(1,6);
h(1) = plot(1:numel(y), y, 'ko', 'MarkerFaceColor','k', 'MarkerSize', 2.5);
for k = 1:5
    p = theta_to_params(TH(k,:)); x0 = dengue_initial(p, TH(k,9), TH(k,7), TH(k,8));
    out = dengue_simulate(p, x0, 156);
    h(k+1) = plot(1:156, out.reported, '-', 'Color', cols(k,:), 'LineWidth', 1.4);
    fprintf('%s: symptomatic 2024/2025/2026 = %.0f / %.0f / %.0f\n', labs{k}, ...
        sum(out.symp(1:52)), sum(out.symp(53:104)), sum(out.symp(105:156)));
end
set(gca,'YScale','log'); ylim([3 1e4]); xline(52.5,':'); xline(104.5,':');
text(14,6.5e3,'2024 (fitted)','Color',[0.35 0.35 0.35]); text(64,6.5e3,'2025 (projected)','Color',[0.35 0.35 0.35]);
text(116,6.5e3,'2026 (projected)','Color',[0.35 0.35 0.35]);
xlabel('week from 1 January 2024'); ylabel('reported cases per week (log scale)');
% legend below the axes, so it cannot cover the year labels or the curves
legend(h, [{'reported 2024'}, labs], 'Box','off','Location','southoutside', ...
       'NumColumns',3,'FontSize',8);
box off;
exportgraphics(fig,'Fig_projection.pdf','ContentType','vector'); exportgraphics(fig,'Fig_projection.png','Resolution',300);
