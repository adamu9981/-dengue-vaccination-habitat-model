%PLOT_FIT Fit figure from fit_revised_result.mat (run after fit_revised).
%   (A) weekly reported cases, model expectation and 95% negative binomial
%       predictive interval; (B) cumulative cases. Saves Fig_fit_revised.pdf/.png.
clear;
S   = load('fit_revised_result.mat');          % thHat, pf, x0, out, y, ...
y   = S.y(:);
mu  = S.out.reported(:);
k   = S.thHat(2);                              % negative binomial size
t   = (1:numel(y))';

% 95% predictive interval of NB(mean mu, size k)
try
    p  = k ./ (k + mu);
    lo = nbininv(0.025, k, p);
    hi = nbininv(0.975, k, p);                 % Statistics and Machine Learning Toolbox
catch
    sd = sqrt(mu + mu.^2 / k);                 % normal approximation if the toolbox is missing
    lo = max(mu - 1.96*sd, 0);
    hi = mu + 1.96*sd;
end

lo = double(lo(:));  hi = double(hi(:));
[wmax, iw] = max(hi - lo);
fprintf('Band check: %d of %d weeks finite; widest at week %d: %.0f to %.0f cases\n', ...
        sum(isfinite(lo) & isfinite(hi)), numel(lo), iw, lo(iw), hi(iw));
ok = isfinite(lo) & isfinite(hi);

% fit statistics
r     = y - mu;
R2    = 1 - sum(r.^2) / sum((y - mean(y)).^2);
cover = 100 * mean(y >= lo & y <= hi);
fprintf('R^2 = %.3f, RMSE = %.1f, 95%% PI coverage = %.1f%%\n', R2, sqrt(mean(r.^2)), cover);

blue = [0.12 0.37 0.66];
fig = figure('Units','centimeters','Position',[2 2 19 7.5],'Color','w');
tl  = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');

% (A) weekly
ax1 = nexttile(tl); hold(ax1,'on');
band = [0.80 0.87 0.95];                       % light blue, opaque (no transparency needed)
patch(ax1,[t(ok); flipud(t(ok))],[lo(ok); flipud(hi(ok))],band,'EdgeColor','none');
plot(ax1,t,y,'o','MarkerSize',3.5,'MarkerFaceColor',[0.25 0.25 0.25],'MarkerEdgeColor','none');
plot(ax1,t,mu,'-','Color',blue,'LineWidth',1.6);
xlabel(ax1,'week of 2024'); ylabel(ax1,'cases per week');
title(ax1,'A  Weekly','HorizontalAlignment','left','FontWeight','normal');
legend(ax1,{'95% predictive interval','reported','model'},'Box','off','Location','northeast');
box(ax1,'off'); xlim(ax1,[0 numel(y)+1]);

% (B) cumulative
ax2 = nexttile(tl); hold(ax2,'on');
plot(ax2,t,cumsum(y),'o','MarkerSize',3.5,'MarkerFaceColor',[0.25 0.25 0.25],'MarkerEdgeColor','none');
plot(ax2,t,cumsum(mu),'-','Color',blue,'LineWidth',1.6);
xlabel(ax2,'week of 2024'); ylabel(ax2,'cumulative cases');
title(ax2,'B  Cumulative','HorizontalAlignment','left','FontWeight','normal');
legend(ax2,{'reported','model'},'Box','off','Location','northwest');
box(ax2,'off'); xlim(ax2,[0 numel(y)+1]);

exportgraphics(fig,'Fig_fit_revised.pdf','ContentType','vector');
exportgraphics(fig,'Fig_fit_revised.png','Resolution',300);
