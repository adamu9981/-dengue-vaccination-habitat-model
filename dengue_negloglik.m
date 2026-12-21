function [obj, nll, pen, foi] = dengue_negloglik(th, y, p, fixed)
%DENGUE_NEGLOGLIK Penalised negative-binomial negative log-likelihood.
% obj = nll + pen, where pen = 0.5*((log(mean FOI) - log(foi_hat))/foi_sd)^2
% anchors the season-averaged force of infection to the serology-based
% estimate (same values as the companion two-vaccine paper).
% th = [tc knb K Mamp rho oR eh0 id0 sh0]; fixed: struct whose fields
% override entries of th (used for profiling), e.g. fixed.sh0 = 0.02.
names = {'tc','knb','K','Mamp','rho','oR','eh0','id0','sh0'};
v = cell2struct(num2cell(th(:)'), names, 2);
if nargin > 3 && ~isempty(fixed)
    fn = fieldnames(fixed);
    for i = 1:numel(fn), v.(fn{i}) = fixed.(fn{i}); end
end
p.tc = v.tc; p.K = v.K; p.Mamp = v.Mamp; p.rho = v.rho; p.oR = v.oR; p.eps = 0;
foi_hat = 3*0.019/52;  foi_sd = log(2)/1.96;   % Rayong 2010 serosurvey (Rodriguez-Barraquer et al. 2014): 3 heterologous serotypes x 0.019/yr
try
    x0  = dengue_initial(p, v.sh0, v.eh0, v.id0);
    out = dengue_simulate(p, x0, numel(y));
    mu  = max(out.reported, 1e-8);
    foi = out.foi_mean;
catch
    obj = 1e10; nll = 1e10; pen = 0; foi = NaN; return
end
k = v.knb;  y = y(:);
ll = gammaln(y+k) - gammaln(k) - gammaln(y+1) + k*log(k./(k+mu)) + y.*log(mu./(k+mu));
nll = -sum(ll);
pen = 0.5*((log(foi) - log(foi_hat))/foi_sd)^2;
obj = nll + pen;
if ~isfinite(obj), obj = 1e10; end
end
