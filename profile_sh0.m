%PROFILE_SH0 Profile of the penalised objective over the initial unprotected fraction sh0.
% The likelihood has a long, flat ridge: as sh0 rises, the waning rate rho must
% fall slowly while the other parameters barely move. A single start per node
% can stall on that ridge, so each node is refitted from several starts:
%   pass 1 (upward):   the previous node; the previous node with rho lowered
%                      in proportion; and the published estimate for that node
%                      (WARM_START = true, as in fit_revised.m)
%   pass 2 (downward): the neighbouring node above, kept only if it improves the fit.
% Delta is reported against the best value found anywhere (fit or profile).
% Expected run time: about 20-30 minutes. Optional: fig_profile.m falls back
% to the values of Table 4 of the paper if profile_sh0_result.mat is missing.
clear;
S  = load('fit_revised_result.mat');           % thHat, nllHat, y from fit_revised
y  = S.y;  thHat = S.thHat(:)';  nllHat = S.nllHat;
p  = dengue_params();
grid = [0.002 0.005 0.012 0.035 0.100 0.200];
lb = [10 1 0.01 0 0 0 1e-5 1e-6 0.002];  ub = [40 200 20 5 0.05 0.95 5e-3 0.1 0.30];
fmOpts = optimoptions('fmincon','Display','off','MaxFunctionEvaluations',800, ...
                      'StepTolerance',1e-9,'OptimalityTolerance',1e-6, ...
                      'TypicalX', max(abs(thHat),1e-4));
n = numel(grid); TH = nan(n,9); F = inf(n,1);
WARM_START = true;    % also start each node from the published estimate (Table 4)
PUB = [19.172353 45.823566 0.058564136 4.7492156 0.0014642286 8.8891493e-06 0.00086248957 0.014404688 0.002
       19.175399 45.497874 0.056815106 4.8906162 0.0014798889 4.3331959e-07 0.00085323816 0.014850394 0.005
       19.182645 45.808406 0.058339400 4.7431080 0.0014256413 6.1894390e-07 0.00086428824 0.014326199 0.012
       19.206024 45.688658 0.058013658 4.7340640 0.0013360974 4.8968511e-05 0.00086555133 0.014185681 0.035
       19.268528 45.435680 0.056762997 4.7185682 0.0010960633 1.1547773e-05 0.00086836076 0.013839098 0.100
       19.353258 45.045033 0.055016436 4.6953530 0.00074324652 0.00014579472 0.00087351270 0.013377038 0.200];

% ---- pass 1: upward continuation
prev = thHat; prevS = thHat(9);
fprintf('profile_sh0 (version with warm starts, 8 Dec 2026)\n');
for j = 1:n
    s = grid(j);
    st = {prev, prev};  st{2}(5) = prev(5)*max(0.5, 1 - 2.6*(s - prevS));   % rho lowered along the ridge
    if WARM_START, st{end+1} = PUB(j,:); end
    for k = 1:numel(st)
        [th, f] = fitnode(st{k}, s, y, p, lb, ub, fmOpts);
        if f < F(j), F(j) = f; TH(j,:) = th; end
    end
    prev = TH(j,:); prevS = s;
    fprintf('pass 1  sh0=%.3f  obj=%.3f\n', s, F(j));
end
% ---- pass 2: downward sweep from the neighbour above
for j = n-1:-1:1
    s = grid(j); st = TH(j+1,:);
    [th, f] = fitnode(st, s, y, p, lb, ub, fmOpts);
    if f < F(j) - 1e-6, F(j) = f; TH(j,:) = th; fprintf('pass 2  sh0=%.3f  improved to %.3f\n', s, f); end
end

% ---- thresholds along the profile
ref = min([nllHat; F]);
if ref < nllHat - 1e-3
    fprintf('Note: the profile found a better optimum (%.3f) than fit_revised (%.3f); Delta uses the better one.\n', ref, nllHat);
end
res = nan(n, 7);      % sh0, dObj, K, R0, R0per, Re0, c*
for j = 1:n
    thB = TH(j,:);
    pf = p; pf.tc=thB(1); pf.K=thB(3); pf.Mamp=thB(4); pf.rho=thB(5); pf.oR=thB(6);
    [R0a, mstar] = dengue_R0(pf);
    x0  = dengue_initial(pf, thB(9), thB(7), thB(8));
    Re0 = R0a*sqrt((x0(10)/mstar)*(x0(1)+(1-pf.oR)*x0(2))*(1-x0(11)));
    R0p = dengue_periodic_R0(pf, 1e-4);
    res(j,:) = [grid(j), F(j)-ref, pf.K, R0a, R0p, Re0, 1-R0p^-2];
    fprintf('sh0=%.3f  dObj=%5.2f  K=%.3f  R0=%.2f  R0per=%.2f  Re0=%.3f  c*=%.3f\n', res(j,:));
end
save profile_sh0_result.mat res TH F

function [th, f] = fitnode(th0, s, y, p, lb, ub, fmOpts)
% Fit all parameters except sh0, which is held at s.
fx.sh0 = s; th0(9) = s;
free = 1:8;
obj = @(z) dengue_negloglik([z, s], y, p, fx);
z0 = min(max(th0(free), lb(free)), ub(free));
f0 = obj(z0);
[z, f] = fmincon(obj, z0, [],[],[],[], lb(free), ub(free), [], ...
                 optimoptions(fmOpts, 'TypicalX', max(abs(z0),1e-4)));
if ~(f <= f0), z = z0; f = f0; end      % never return worse than the start
th = [z, s];
end
