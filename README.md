# DESMACKO for PV parameter estimation

MATLAB code for **DESMACKO**, a differential evolution-guided simplified multi-agent cubature Kalman optimizer, and for the experiments that compare it with the original **MACKO** on five photovoltaic (PV) parameter estimation problems.

| Problem | Device | Model | Parameters |
|---|---|---|---|
| `SDM` | RTC France silicon cell | single-diode | 5 |
| `DDM` | RTC France silicon cell | double-diode | 7 |
| `PWP201` | Photowatt-PWP201 module | single-diode, module level | 5 |
| `STP6` | STP6-120/36 module | single-diode, cell level | 5 |
| `STM6` | STM6-40/36 module | single-diode, cell level | 5 |

## Requirements

MATLAB (tested with R2024a). No toolbox is needed.

## Quick start

```matlab
[lb, ub, dim, fobj] = pv_problem('SDM');
[rmse, x, conv] = DESMACKO(fobj, lb, ub, dim, 200, 40000, 17.25, 19.20, 1);
```

The last input is the random seed. `x` is ordered as `[Iph, Isd, Rs, n, Rsh]`
(`[Iph, Isd1, Isd2, Rs, n1, n2, Rsh]` for the DDM), and `conv(t)` is the best RMSE after `t*N` evaluations.

## Files

| File | Content |
|---|---|
| `DESMACKO.m` | DESMACKO, one run |
| `MACKO.m` | MACKO, one run |
| `DESMACKO_ablation.m` | DESMACKO with each modification M1-M4 switched on or off |
| `pv_problem.m` | search bounds and RMSE objective of the five problems |
| `pv_data.m` | measured I-V data |
| `pv_model_current.m` | model current from the implicit equation (`fzero`, tolerance 1e-14) |
| `pv_settings.m` | evaluation budgets, best-known RMSE values and population size |
| `run_main.m` | DESMACKO and MACKO, 30 runs per problem, seeds 1-30 |
| `run_independent_seeds.m` | DESMACKO, MACKO and the tuned MACKO with seeds 31-60 |
| `run_double_budget.m` | DESMACKO on the SDM and DDM with 1x and 2x the budget |
| `run_ablation.m` | ablation study of the four modifications |
| `run_tuning.m` | two-stage grid search for `beta1` and `beta2` on the SDM |
| `verify_reproduction.m` | checks that the published runs are reproduced |
| `run_case.m`, `run_experiment.m`, `write_results.m` | helpers used by the run scripts |

## Settings

| Setting | Value |
|---|---|
| Agents `N` | 200 |
| maxFES | 40,000 (SDM), 1,050,000 (DDM), 750,000 (modules) |
| DESMACKO | `beta1 = 17.25`, `beta2 = 19.20`, scale factor 0.5 |
| MACKO | `beta1 = beta2 = 12` (published setting); tuned: `beta1 = 18.5`, `beta2 = 19` |
| Success level | RMSE within 0.01% of the best-known value |

## Reproducing the results

Run any `run_*.m` script from this folder. Each finished case is saved as a `.mat` file in a
`results_*` folder, and the script writes a summary table and a table of all runs as CSV files.
Cases that are already saved are loaded and not run again, so an interrupted script can be restarted.

Run `r` uses the seed `r` through `rng(r)` with the default MATLAB generator.
`verify_reproduction.m` reruns part of the study and compares the final RMSE values with the published ones.
GNU Octave generates different random numbers, so the published values are reproduced in MATLAB only.

## Results of the study

The `results` folder holds the outputs of every run reported in the paper, as CSV files:

| File | Content |
|---|---|
| `Settings.csv` | agents, budget, iterations, coefficients and success tolerance of each case |
| `Main_AllRuns.csv` | final RMSE, run time, evaluations to success and estimated parameters of all runs, seeds 1-30 |
| `Fit_BestSolution.csv` | measured and calculated current and power at every measured point for the best run |
| `IndependentSeeds_AllRuns.csv` | DESMACKO, MACKO and the tuned MACKO with seeds 31-60 |
| `DoubleBudget_AllRuns.csv` | DESMACKO on the SDM and DDM with 1x and 2x the budget |
| `Ablation_AllRuns.csv` | all variants of the ablation study |
| `MACKO_Tuning_Coarse.csv`, `MACKO_Tuning_Fine.csv` | grid search of `beta1` and `beta2` for MACKO on the SDM |

Parameters are in the order `[Iph, Isd, Rs, n, Rsh]`, or `[Iph, Isd1, Isd2, Rs, n1, n2, Rsh]` for the DDM, in A, ohm and dimensionless units.
`FEsToSuccess` is empty (NaN) when a run did not reach the success level.

## Statistical analysis

`analysis/statistics.py` recomputes the statistics reported in the paper from the CSV files in `results`:
the mean RMSE reductions with their bootstrap 95% confidence intervals, the Wilcoxon rank-sum and signed-rank tests with the Holm correction,
the Vargha-Delaney effect size, the success rates with their exact (Clopper-Pearson) intervals, the run-time reduction with its bootstrap interval, the results of the independent seeds, the doubled budget and the ablation study,
the fit metrics of the best solutions and the spread and correlation of the estimated parameters.

```
cd analysis
python statistics.py
```

It needs Python 3 with numpy, pandas and scipy (the paper used SciPy 1.18) and writes `statistics.xlsx` next to the script.
The bootstrap uses a fixed seed, so its intervals are reproduced exactly.

## Citation

If you use this code, please cite:

> M. A. Islam, Z. Musa, M. A. Ahmad, M. S. Jadin, A. Flah, "A differential evolution-guided simplified multi-agent cubature Kalman optimizer for parameter estimation of photovoltaic cell and module models," *Results in Engineering* (under review).
