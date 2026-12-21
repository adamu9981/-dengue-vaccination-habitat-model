%FIT_REVISED Maximum-likelihood fit of the revised model to 2024 HR11 data.
% Needs: hr11_2024_weekly.csv with columns week,cases (51 weeks of 2024).
% Toolboxes: Global Optimization (particleswarm), Optimization (fmincon).
clear; rng(2024);
D = readtable('hr11_2024_weekly.csv');
y = D.cases;
DROP_LAST_WEEK = false;  % set true only if the CSV still contains the incomplete final week (51 weeks of 2024)
if DROP_LAST_WEEK, y = y(1:end-1); end
p = dengue_params();
%        tc   knb   K     Mamp  rho    oR    eh0    id0   sh0
lb   = [ 10,  1,    0.01, 0,    0,     0,    1e-5,  1e-6, 0.002];
ub   = [ 40,  200,  20,   5,    0.05,  0.95, 5e-3,  0.1,  0.30 ];
obj  = @(th) dengue_negloglik(th, y, p, []);   % penalised (serology) objective
WARM_START = true;   % true: skip the particle swarm and start from the known optimum (minutes)
                     % false: full global search (about 36,000 model runs, hours)
if WARM_START
    %      tc       knb      K        Mamp     rho        oR        eh0        id0       sh0
    th0 = [19.170485, 45.885522, 0.059371437, 4.7250394, 0.0014515001, 8.3531655e-06, 0.00086438141, 0.014336494, 0.0020322297];
else
    psoOpts = optimoptions('particleswarm','SwarmSize',120,'MaxIterations',300, ...
                           'Display','iter','UseParallel',false);   % set true if Parallel Toolbox available
    th0 = particleswarm(obj, numel(lb), lb, ub, psoOpts);
end
fmOpts = optimoptions('fmincon','Display','iter','MaxFunctionEvaluations',5e3);
[thHat, nllHat] = fmincon(obj, th0, [],[],[],[], lb, ub, [], fmOpts);

% --- report ---------------------------------------------------------------
names = {'tc','knb','K','Mamp','rho','oR','eh0','id0','sh0'};
pf = p; pf.tc=thHat(1); pf.K=thHat(3); pf.Mamp=thHat(4); pf.rho=thHat(5); pf.oR=thHat(6);
x0  = dengue_initial(pf, thHat(9), thHat(7), thHat(8));
out = dengue_simulate(pf, x0, numel(y));
[R0a, mstar] = dengue_R0(pf);              % at baseline K0
R0p = dengue_periodic_R0(pf);              % seasonal (Wang-Zhao)
Seff0 = x0(1) + (1-pf.oR)*x0(2);           % effective susceptibility at week 0
Re0 = R0a*sqrt((x0(10)/mstar)*Seff0*(1-x0(11)));   % instantaneous at t=0, uses actual m(0)
fH  = 9/sum(out.hosp);                     % case fatality among admissions -> 9 deaths
resid = (y - out.reported)./sqrt(out.reported + out.reported.^2/thHat(2));
fprintf('\nMLE (nll = %.3f)\n', nllHat);
for i=1:numel(names), fprintf('  %-4s = %.5g\n', names{i}, thHat(i)); end
fprintf('R0 (K0) = %.3f | periodic R0 = %.3f | Re(0) = %.3f\n', R0a, R0p, Re0);
fprintf('Reported model total = %.0f vs observed %.0f\n', sum(out.reported), sum(y));
fprintf('True symptomatic = %.0f | admissions = %.0f | f_H = %.4f\n', ...
        sum(out.symp), sum(out.hosp), fH);
fprintf('Pearson residuals: mean %.3f, sd %.3f\n', mean(resid), std(resid));
[s,k] = dengue_bif_sign(pf);
fprintf('Bifurcation at eps=0: %s (k = %.3f)\n', ternary(s<0,'forward','backward'), k);
save fit_revised_result.mat thHat nllHat pf x0 out R0a R0p Re0 fH y
plot_fit;   % draws Fig_fit_revised.pdf/.png from the saved result

function o = ternary(c,a,b), if c, o=a; else, o=b; end, end
