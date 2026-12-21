%SCENARIO_GRID Combined vaccination x larval-habitat reduction scenarios (data for Fig_combined).
clear; [pf, th, x0] = fitted_params();
fH = 0.0019; if isfile('fit_revised_result.mat'), S = load('fit_revised_result.mat','fH'); fH = S.fH; end   % deaths per admission
epsGrid = [0 0.0025 0.005 0.01 0.02 0.05];                         % per week
cGrid   = [0 0.2 0.4 0.5 0.6 0.7 0.8 0.9 0.95];                    % proportional reduction of K(t)
nE = numel(epsGrid); nC = numel(cGrid);
R0per = nan(nE,nC); cases = nan(nE,nC); hosp = nan(nE,nC); deaths = nan(nE,nC); cover = nan(nE,1);
% Exact shortcuts (Section 5.2): the vector equations are homogeneous of degree one in (a,m,K),
% so the vector orbit scales with (1-c); and R0per scales with sqrt(S0(eps)*(1-c)).
% One periodic R0 and one vector orbit are therefore enough for the whole grid.
q0 = pf; q0.eps = 0; R0base = dengue_periodic_R0(q0, 1e-5);
[~, A1, Mv1] = dengue_vector_orbit(pf, 3);
for i = 1:nE
    for j = 1:nC
        q = pf; q.eps = epsGrid(i); q.K = pf.K*(1-cGrid(j));
        xi0 = x0; xi0(9) = A1(1)*(1-cGrid(j)); xi0(10) = Mv1(1)*(1-cGrid(j));
        out = dengue_simulate(q, xi0, 52);
        S0 = (pf.muh + (1-pf.oV)*q.eps)/(pf.muh + q.eps);
        R0per(i,j) = R0base*sqrt(S0*(1-cGrid(j)));
        cases(i,j) = sum(out.symp); hosp(i,j) = sum(out.hosp); deaths(i,j) = fH*hosp(i,j);
        if j == 1, cover(i) = out.covered; end
        fprintf('eps=%.4f c=%.2f  R0per=%.3f  symptomatic=%.0f\n', epsGrid(i), cGrid(j), R0per(i,j), cases(i,j));
    end
end
save scenario_grid_result.mat epsGrid cGrid R0per cases hosp deaths cover
