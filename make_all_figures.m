%MAKE_ALL_FIGURES Reproduce every data/model figure of the paper in MATLAB.
% Run from this folder with hr11_2024_weekly.csv present. Order matters only
% for the files that read saved results. Approximate run times in brackets.
%
%   fit_revised      -> fit_revised_result.mat, Fig_fit_revised   [2-5 min, warm start]
%   profile_sh0      -> profile_sh0_result.mat                    [20-30 min, optional]
%   scenario_grid    -> scenario_grid_result.mat                  [1-3 min]
%
fit_revised;         % includes plot_fit -> Fig_fit_revised
fig_dfe;             % Fig_dfe              [<1 min]
fig_basin;           % Fig_basin_EE         [1-3 min]
profile_sh0;         % (optional; fig_profile falls back to Table 4 values)
fig_profile;         % Fig_profile_revised  [<1 min]
scenario_grid;       %
fig_combined;        % Fig_combined         [<1 min]
fig_projection;      % Fig_projection       [<1 min]
fig_bifurcation;     % Fig_bifurcation_revised [5-15 min]
fig_contours;        % Fig_contours         [1-2 min]
fig_prcc;            % Fig_PRCC, Fig_PRCC_scatter [15-30 min]
