%FIG_COMBINED Combined vaccination and habitat reduction (Fig_combined). Run scenario_grid first.
clear; S = load('scenario_grid_result.mat');
E = S.epsGrid; C = S.cGrid;
rowlab = arrayfun(@(e,c) sprintf('%.4g (%.0f%%)', e, 100*c), E(:), S.cover(:), 'UniformOutput', false);
collab = arrayfun(@(c) sprintf('%d', round(100*c)), C, 'UniformOutput', false);
fig = figure('Color','w','Units','centimeters','Position',[2 2 21 8.5]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
% (A) periodic R0, white at 1
nexttile; imagesc(S.R0per); set(gca,'YDir','normal'); colormap(gca, rdbu_map(256,0,1,2)); caxis([0 2]);
for i = 1:numel(E), for j = 1:numel(C)
    v = S.R0per(i,j); text(j,i,sprintf('%.2f',v),'HorizontalAlignment','center','FontSize',7, ...
        'Color', ternary(v<0.4 || v>1.6, [1 1 1], [0 0 0]));
end, end
set(gca,'XTick',1:numel(C),'XTickLabel',collab,'YTick',1:numel(E),'YTickLabel',rowlab,'FontSize',8);
xlabel('habitat reduction c (%)'); ylabel('\epsilon (wk^{-1}) and share vaccinated');
title('A  Periodic R_0','HorizontalAlignment','left','FontWeight','normal');
% (B) symptomatic infections (thousands)
nexttile; M = S.cases/1000; imagesc(M); set(gca,'YDir','normal');
colormap(gca, interp1([0 1],[0.97 0.97 0.97; 0.03 0.19 0.42],linspace(0,1,256))); caxis([0 max(M(:))]);
for i = 1:numel(E), for j = 1:numel(C)
    v = M(i,j); text(j,i,sprintf('%.1f',v),'HorizontalAlignment','center','FontSize',7, ...
        'Color', ternary(v > 0.6*max(M(:)), [1 1 1], [0 0 0]));
end, end
set(gca,'XTick',1:numel(C),'XTickLabel',collab,'YTick',1:numel(E),'YTickLabel',rowlab,'FontSize',8);
xlabel('habitat reduction c (%)');
title('B  Symptomatic infections, 52 wk (thousands)','HorizontalAlignment','left','FontWeight','normal');
exportgraphics(fig,'Fig_combined.pdf','ContentType','vector'); exportgraphics(fig,'Fig_combined.png','Resolution',300);

function o = ternary(c,a,b), if c, o=a; else, o=b; end, end
