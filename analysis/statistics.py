"""Statistics reported in the paper, computed from the CSV files in ../results.

Usage:  python statistics.py
Requires numpy, pandas and scipy. Writes statistics.xlsx next to this script.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
RES = HERE.parent / 'results'
PROBLEMS = ['SDM', 'DDM', 'PWP201', 'STP6-120/36', 'STM6-40/36']
BEST_KNOWN = dict(zip(PROBLEMS, [9.8602e-4, 9.8248e-4, 2.4250e-3, 1.5865799e-2, 1.79436328e-3]))
LEVELS = [1e-4, 1e-3, 1e-2]          # success levels: 0.01 %, 0.1 % and 1 % above the best-known RMSE
N_BOOT = 10000
rng = np.random.default_rng(1)       # fixed seed, so the bootstrap intervals are reproducible

main = pd.read_csv(RES / 'Main_AllRuns.csv')
indep = pd.read_csv(RES / 'IndependentSeeds_AllRuns.csv')
budget = pd.read_csv(RES / 'DoubleBudget_AllRuns.csv')
ablation = pd.read_csv(RES / 'Ablation_AllRuns.csv')
fit = pd.read_csv(RES / 'Fit_BestSolution.csv')


def rmse(df, case_col, case, problem):
    d = df[(df[case_col] == case) & (df.Problem == problem)].sort_values('Seed')
    return d.FinalRMSE.to_numpy()


def ranksum(x, y):
    return stats.mannwhitneyu(x, y, alternative='two-sided', method='asymptotic', use_continuity=True).pvalue


def signrank(x, y):
    if np.all(x == y):
        return np.nan
    return stats.wilcoxon(x, y, method='approx', zero_method='wilcox').pvalue


def a12(x, y):
    """Probability that a run of x ends with a lower RMSE than a run of y (ties count one half)."""
    return (np.sum(x[:, None] < y[None, :]) + 0.5 * np.sum(x[:, None] == y[None, :])) / (len(x) * len(y))


def holm(p):
    p = np.asarray(p, float)
    order, m, adj, running = np.argsort(p), len(p), np.empty(len(p)), 0.0
    for k, i in enumerate(order):
        running = max(running, min(1.0, (m - k) * p[i]))
        adj[i] = running
    return adj


def boot_mean(x):
    idx = rng.integers(0, len(x), (N_BOOT, len(x)))
    return np.percentile(x[idx].mean(1), [2.5, 97.5])


def boot_reduction(x, y):
    """95 % interval of the percentage by which the mean of x is lower than the mean of y."""
    i = rng.integers(0, len(x), (N_BOOT, len(x)))
    j = rng.integers(0, len(y), (N_BOOT, len(y)))
    r = 100 * (y[j].mean(1) - x[i].mean(1)) / y[j].mean(1)
    return np.percentile(r, [2.5, 97.5])


def success_rate(x, problem, level):
    return 100 * np.mean(x <= BEST_KNOWN[problem] * (1 + level))


def compare(x, y):
    return dict(Reduction_pct=100 * (y.mean() - x.mean()) / y.mean(), p_ranksum=ranksum(x, y),
                p_signrank=signrank(x, y), A12=a12(x, y))


tables = {}

# DESMACKO vs MACKO, seeds 1-30 (Tables 4 and 5).  The bootstrap calls keep the order used for the paper.
rows = []
for p in PROBLEMS:
    x, y = rmse(main, 'Algorithm', 'DESMACKO', p), rmse(main, 'Algorithm', 'MACKO', p)
    lo_x, hi_x = boot_mean(x)[0], boot_mean(x)[1]
    lo_y, hi_y = boot_mean(y)[0], boot_mean(y)[1]
    lo_r, hi_r = boot_reduction(x, y)[0], boot_reduction(x, y)[1]
    r = dict(Problem=p, Mean_DESMACKO=x.mean(), Mean_MACKO=y.mean(), **compare(x, y),
             Reduction_CI95_low=lo_r, Reduction_CI95_high=hi_r,
             Mean_DESMACKO_CI95=(lo_x, hi_x), Mean_MACKO_CI95=(lo_y, hi_y))
    for lev in LEVELS:
        r[f'SR_DESMACKO_{100 * lev:g}pct'] = success_rate(x, p, lev)
        r[f'SR_MACKO_{100 * lev:g}pct'] = success_rate(y, p, lev)
    rows.append(r)
t = pd.DataFrame(rows)
t['p_ranksum_Holm'], t['p_signrank_Holm'] = holm(t.p_ranksum), holm(t.p_signrank)
tables['DESMACKO_vs_MACKO'] = t

# Independent seeds 31-60 and equal tuning effort (Tables 6 and 7)
D, M, MT = 'DESMACKO (17.25, 19.20)', 'MACKO (12, 12)', 'MACKO (18.5, 19)'
rows = []
for p in PROBLEMS:
    x, x0 = rmse(indep, 'Case', D, p), rmse(main, 'Algorithm', 'DESMACKO', p)
    r = dict(Problem=p, Mean_DESMACKO_31_60=x.mean(), Change_vs_seeds_1_30_pct=100 * (x.mean() - x0.mean()) / x0.mean(),
             p_ranksum_seed_sets=ranksum(x, x0))
    for case, tag in [(M, 'published'), (MT, 'tuned')]:
        r.update({f'{k}_{tag}': v for k, v in compare(x, rmse(indep, 'Case', case, p)).items()})
    rows.append(r)
t = pd.DataFrame(rows)
for tag in ['published', 'tuned']:
    t[f'p_ranksum_{tag}_Holm'] = holm(t[f'p_ranksum_{tag}'])
    t[f'p_signrank_{tag}_Holm'] = holm(t[f'p_signrank_{tag}'])
tables['Independent_seeds'] = t

# Doubled budget (Table 8)
rows = []
for p in budget.Problem.unique():
    x1 = rmse(budget, 'Case', 'DESMACKO budget x1', p)
    x2 = rmse(budget, 'Case', 'DESMACKO budget x2', p)
    r = dict(Problem=p, Mean_x1=x1.mean(), Mean_x2=x2.mean(), Change_pct=100 * (x2.mean() - x1.mean()) / x1.mean(),
             p_signrank=signrank(x1, x2))
    for lev in LEVELS:
        r[f'SR_x1_{100 * lev:g}pct'], r[f'SR_x2_{100 * lev:g}pct'] = success_rate(x1, p, lev), success_rate(x2, p, lev)
    rows.append(r)
tables['Double_budget'] = pd.DataFrame(rows)

# Ablation (Table 9)
rows = []
for case in ablation.Case.unique():
    for p in PROBLEMS:
        x = rmse(ablation, 'Case', case, p)
        f = rmse(ablation, 'Case', 'DESMACKO (all)', p)
        tx = ablation[(ablation.Case == case) & (ablation.Problem == p)].Time_s.mean()
        tf = ablation[(ablation.Case == 'DESMACKO (all)') & (ablation.Problem == p)].Time_s.mean()
        rows.append(dict(Variant=case, Problem=p, Mean=x.mean(), Change_vs_DESMACKO_pct=100 * (x.mean() - f.mean()) / f.mean(),
                         SR_001pct=success_rate(x, p, 1e-4), p_signrank_vs_DESMACKO=signrank(x, f),
                         Time_ratio_vs_DESMACKO=tx / tf))
tables['Ablation'] = pd.DataFrame(rows)

# Fit of the best solutions (Tables 16 and 17)
rows = []
for (alg, p), d in fit.groupby(['Algorithm', 'Problem'], sort=False):
    for q, m, c in [('Current', d.I_meas, d.I_cal), ('Power', d.P_meas, d.P_cal)]:
        e = (c - m).to_numpy()
        rows.append(dict(Algorithm=alg, Problem=p, Quantity=q, RMSE=np.sqrt(np.mean(e ** 2)), MAE=np.mean(np.abs(e)),
                         MaxAE=np.max(np.abs(e)), SAE=np.sum(np.abs(e)),
                         R2=1 - np.sum(e ** 2) / np.sum((m - m.mean()) ** 2)))
tables['Fit'] = pd.DataFrame(rows)

# Spread and correlation of the DESMACKO parameters (Section 7.5); DDM: D1 is the diode with the lower n
rows, corr = [], []
for p in PROBLEMS:
    d = main[(main.Algorithm == 'DESMACKO') & (main.Problem == p)]
    if p == 'DDM':
        d = d.copy()
        swap = d.n1 > d.n2
        d.loc[swap, ['Isd1', 'Isd2', 'n1', 'n2']] = d.loc[swap, ['Isd2', 'Isd1', 'n2', 'n1']].to_numpy()
        names = ['Iph', 'Isd1', 'Isd2', 'Rs', 'n1', 'n2', 'Rsh']
    else:
        names = ['Iph', 'Isd', 'Rs', 'n', 'Rsh']
    for nm in names:
        s = d[nm].to_numpy()
        rows.append(dict(Problem=p, Parameter=nm, Mean=s.mean(), CV_pct=100 * s.std(ddof=1) / abs(s.mean())))
    if p in ('SDM', 'DDM'):
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                rho, pv = stats.spearmanr(d[names[i]], d[names[j]])
                corr.append(dict(Problem=p, Pair=f'{names[i]}-{names[j]}', Spearman_rho=rho, p=pv))
tables['Parameter_spread'] = pd.DataFrame(rows)
tables['Parameter_correlation'] = pd.DataFrame(corr)

# Bootstrap interval of the run-time reduction and exact (Clopper-Pearson) intervals of the success rates, seeds 1-30
def clopper_pearson(k, n, alpha=0.05):
    lo = 0.0 if k == 0 else stats.beta.ppf(alpha / 2, k, n - k + 1)
    hi = 1.0 if k == n else stats.beta.ppf(1 - alpha / 2, k + 1, n - k)
    return 100 * lo, 100 * hi


rows = []
for p in PROBLEMS:
    d = main[main.Problem == p]
    tx = d[d.Algorithm == 'DESMACKO'].sort_values('Seed').Time_s.to_numpy()
    ty = d[d.Algorithm == 'MACKO'].sort_values('Seed').Time_s.to_numpy()
    lo, hi = boot_reduction(tx, ty)
    r = dict(Problem=p, Time_reduction_pct=100 * (ty.mean() - tx.mean()) / ty.mean(), Time_CI95_low=lo, Time_CI95_high=hi)
    for alg in ['DESMACKO', 'MACKO']:
        x = rmse(main, 'Algorithm', alg, p)
        for lev in LEVELS:
            k = int(np.sum(x <= BEST_KNOWN[p] * (1 + lev)))
            lo, hi = clopper_pearson(k, len(x))
            r[f'SR_{alg}_{100 * lev:g}pct'] = f'{k}/{len(x)}'
            r[f'SR_{alg}_{100 * lev:g}pct_CI95'] = f'[{np.floor(10 * lo) / 10:.1f}, {np.ceil(10 * hi) / 10:.1f}]'
    rows.append(r)
tables['Time_and_SR_intervals'] = pd.DataFrame(rows)

with pd.ExcelWriter(HERE / 'statistics.xlsx') as w:
    for name, t in tables.items():
        t.to_excel(w, sheet_name=name, index=False)
pd.set_option('display.width', 200)
pd.set_option('display.max_columns', 30)
for name, t in tables.items():
    print(f'\n== {name}\n{t.to_string(index=False)}')
