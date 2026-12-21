# Dengue vaccination and larval habitat reduction: MATLAB code and data

MATLAB code and data for the paper

> **When can vaccination and larval habitat reduction eliminate dengue? A model with waning cross-protection and a dynamic aquatic stage**
> Adamu Yusha'u, Usa Wannasingha Humphries, Angkool Wangwongchai.
> Submitted to the *Journal of Mathematical Biology*.

The code fits a dengue transmission model to weekly surveillance data from Health Region 11, southern Thailand (2024), and reproduces every model figure and result in the paper. That includes the calibration, the reproduction numbers (autonomous and periodic), the profile likelihood, the vaccination × habitat-reduction scenarios, the bifurcation analysis and the LHS–PRCC sensitivity analysis.

## Repository layout

| Location | Contents |
|---|---|
| top level (`*.m`) | MATLAB implementation: model, fitting, profiles, scenarios and every figure |
| `hr11_2024_weekly.csv` | Weekly reported cases, Health Region 11, 2024 (51 weeks) |
| `LICENSE` | MIT licence for the code |

The code reproduces the published estimates (penalised negative log-likelihood 249.9, periodic R0 1.50) and every figure in the paper.

## Requirements

- MATLAB R2020a or later (`tiledlayout`, `exportgraphics`). The results in the paper were produced with MATLAB R2026b.
- Optimization Toolbox (`fmincon`)
- Global Optimization Toolbox (`particleswarm`), only if you run the fit from scratch (`WARM_START = false`)
- Statistics and Machine Learning Toolbox (`lhsdesign`, `tiedrank`, `tcdf`), only for `fig_prcc.m`

## Data

`hr11_2024_weekly.csv` holds the weekly reported dengue cases in Health Region 11 (Nakhon Si Thammarat and the surrounding provinces) for epidemiological weeks 1–51 of 2024.

| Column | Description |
|---|---|
| `week` | Epidemiological week (1–51) |
| `cases` | Reported dengue cases |

**Source:** Office of Disease Prevention and Control Region 11, Department of Disease Control, Ministry of Public Health, Thailand. DDC Open Data: <https://ddcopendata.ddc.moph.go.th/f/datasetView/658/1> (accessed 16 March 2026). Please cite the original source when you reuse the data.

The force-of-infection anchor used in the fit (0.0011 per week) comes from the Rayong serosurvey of Rodríguez-Barraquer et al. (2014), *American Journal of Epidemiology* 179:353–360. It is coded in `dengue_negloglik.m`.

## Quick start

1. Download or clone this repository and open MATLAB in its folder.
2. If a file named `fit_revised_result.mat` from an earlier run is in the folder, delete it. Otherwise `fitted_params.m` loads the old estimates.
3. Run

   ```matlab
   make_all_figures
   ```

   This fits the model and writes every figure as PDF and PNG. Apart from the PRCC analysis, it takes about 20–30 minutes.

To run one step at a time, follow the order below. A script that reads a `.mat` file must run after the script that writes it.

## Files

### Model functions

| File | Purpose |
|---|---|
| `dengue_params.m` | Fixed parameter values (Table 2 of the paper) |
| `dengue_rhs.m` | Right-hand side of the 13-state ODE system |
| `dengue_season.m` | Seasonal carrying-capacity pulse M(t) |
| `dengue_vector_orbit.m` | Periodic disease-free vector orbit |
| `dengue_initial.m` | Initial state at week 0 |
| `dengue_simulate.m` | Simulates weekly cases, admissions and coverage |
| `dengue_R0.m` | Basic reproduction number of the autonomous model (Eq. 14) |
| `dengue_periodic_R0.m` | Periodic reproduction number (Wang & Zhao 2008) |
| `dengue_bif_sign.m` | Sign of the bifurcation coefficient (Theorem on the direction of bifurcation) |
| `dengue_ee.m` | Endemic equilibria |
| `theta_to_params.m`, `fitted_params.m` | Map fitted parameters into the model; load the current estimates |
| `prcc_calc.m`, `rdbu_map.m` | Helpers: partial rank correlation; diverging colour map |

### Analysis and figure scripts (in run order)

| Script | Output | Approx. time |
|---|---|---|
| `fit_revised.m` (calls `plot_fit.m`) | `fit_revised_result.mat`, `Fig_fit_revised` | 2–5 min |
| `fig_dfe.m` | `Fig_dfe` | < 1 min |
| `fig_basin.m` | `Fig_basin_EE` | 1–3 min |
| `profile_sh0.m` | `profile_sh0_result.mat` (optional) | 20–30 min |
| `fig_profile.m` | `Fig_profile_revised` | < 1 min |
| `scenario_grid.m` | `scenario_grid_result.mat` | 1–3 min |
| `fig_combined.m` | `Fig_combined` | < 1 min |
| `fig_projection.m` | `Fig_projection` | < 1 min |
| `fig_bifurcation.m` | `Fig_bifurcation_revised` | 5–15 min |
| `fig_contours.m` | `Fig_contours` | 1–2 min |
| `fig_prcc.m` | `prcc_result.mat`, `Fig_PRCC`, `Fig_PRCC_scatter` | 15–30 min (N = 800) |
| `make_all_figures.m` | Runs everything above in order | |

## Notes

- `fit_revised.m` starts from the published estimates by default (`WARM_START = true`). Set `WARM_START = false` to fit from scratch with a particle swarm; this takes much longer.
- `fig_profile.m` uses the values of Table 4 of the paper if `profile_sh0_result.mat` is missing.
- In `fig_prcc.m`, `N = 400` halves the run time and gives near-identical rankings.
- The headline results should reproduce closely: penalised negative log-likelihood about 249.9, periodic R0 about 1.50, R0 at the baseline habitat about 0.96.

## Citation

If you use this code or data, please cite the paper (full reference to be added on publication).

## Licence

MIT License (see `LICENSE`). The surveillance data remain the property of the Department of Disease Control, Thailand.

## Contact

Adamu Yusha'u, King Mongkut's University of Technology Thonburi, Bangkok, Thailand. Email: adamu.yusha@kmutt.ac.th
