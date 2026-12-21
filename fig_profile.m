%FIG_PROFILE Profile over the initial unprotected fraction (Fig_profile_revised).
% Uses profile_sh0_result.mat (from profile_sh0.m) if present, otherwise the
% values of Table 4 of the paper.
clear;
if isfile('profile_sh0_result.mat')
    S = load('profile_sh0_result.mat'); res = S.res;      % [sh0 dObj K R0 R0per Re0 c*]
else
    res = [0.002 0.00 0.059 0.96 1.50 0.581 0.555; 0.005 0.02 0.057 0.94 1.48 0.576 0.544;
           0.012 0.02 0.058 0.95 1.49 0.582 0.548; 0.020 0.03 0.058 0.95 1.49 0.583 0.547;
           0.035 0.05 0.058 0.95 1.48 0.584 0.545; 0.060 0.10 0.058 0.95 1.48 0.586 0.541;
           0.100 0.16 0.057 0.94 1.47 0.590 0.534; 0.200 0.33 0.055 0.92 1.44 0.597 0.518];
end
s = res(:,1);
fig = figure('Color','w','Units','centimeters','Position',[2 2 19 7]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; semilogx(s, res(:,2), 'o-', 'Color',[0.12 0.37 0.66], 'MarkerFaceColor',[0.12 0.37 0.66], 'MarkerSize',4); hold on;
yline(1.92,'--','Color',[0.4 0.4 0.4]); xlabel('s_h(0)'); ylabel('\Delta(-log L_{pen})');
title('A  Profile','HorizontalAlignment','left','FontWeight','normal'); box off;
nexttile; semilogx(s, res(:,5), 'o-', 'Color',[0.75 0.22 0.17], 'MarkerFaceColor',[0.75 0.22 0.17], 'MarkerSize',4); hold on;
semilogx(s, res(:,4), '^-', 'Color',[0.88 0.56 0.27], 'MarkerFaceColor',[0.88 0.56 0.27], 'MarkerSize',4);
semilogx(s, res(:,6), 's-', 'Color',[0.12 0.37 0.66], 'MarkerFaceColor',[0.12 0.37 0.66], 'MarkerSize',4);
yline(1,':','Color',[0.4 0.4 0.4]); ylim([0 2.2]); xlabel('s_h(0)');
legend({'periodic R_0','R_0 at K_0','R_e(0)'},'Box','off','Location','north','NumColumns',3);
title('B  Reproduction numbers along the profile','HorizontalAlignment','left','FontWeight','normal'); box off;
exportgraphics(fig,'Fig_profile_revised.pdf','ContentType','vector'); exportgraphics(fig,'Fig_profile_revised.png','Resolution',300);
