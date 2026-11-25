"""
Undercoverage diagnostics for the Revised MUS (HH) bound  —  reviewer R1, point 5.

HOW TO USE
----------
1. In your replication loop, for the Revised MUS (HH) bound only, after computing the
   point estimate and its standard error but BEFORE applying the fallback rule, call

       acc.add(est=E_hat, se=SE_hat, k=n_errors_in_sampled_stratum)

   where
       E_hat : estimated total error (exhaustive-stratum error + projected error)
       SE_hat: HH standard error of E_hat, i.e. Ys * sd(taints) / sqrt(ns)
               (0 when the sample standard deviation of the taints is zero)
       k     : number of sampled items in the non-exhaustive stratum with a non-zero taint

   Create one accumulator per cell (population x sample size):

       acc = DiagnosticAccumulator()

2. After the replications of a cell, call

       row = acc.summarise(true_error=E, confidence_levels=(0.80, 0.90, 0.95))

   and append `row` (a dict) to a list, together with your cell keys
   (BV_pop, f_target, corr_target, r_target, sample_size). At the end:

       pd.DataFrame(rows).to_csv('diagnostics_by_cell.csv', index=False)

   One record per replication is kept in memory only within the cell
   (3 floats + 1 int), so memory is not an issue.

WHAT IS REPORTED, PER CELL
--------------------------
n_reps                    replications in the cell
share_zero_var            share of replications with SE = 0 (fallback cases)
mean_k                    mean number of non-zero taints in the sampled stratum
var_ratio                 mean(SE^2) / Var_MC(E_hat)          -> is the variance right on average?
se_mean_over_mc_sd        mean(SE) / SD_MC(E_hat)
corr_est_se               correlation between E_hat and SE    -> the dependence that drives undercoverage
T_q01, T_q05, T_q10, T_q20 quantiles of T = (E_hat - E)/SE, over replications with SE > 0
For each confidence level cl (suffix _80, _90, _95):
  cov_hh                  coverage of E_hat + z*SE, all replications (no fallback)
  cov_hh_nonzero          same, only replications with SE > 0
  cov_oracle              coverage of E_hat + z*SD_MC(E_hat)  -> normal approx. with the TRUE standard error
  p_T_below_minus_z       P(T < -z) among SE > 0  (= non-coverage of the bound, by construction)
  mc_se_cov_hh            Monte Carlo standard error of cov_hh
"""
import numpy as np
from scipy.stats import norm


class DiagnosticAccumulator:
    def __init__(self):
        self.est, self.se, self.k = [], [], []

    def add(self, est, se, k):
        self.est.append(float(est)); self.se.append(float(se)); self.k.append(int(k))

    def summarise(self, true_error, confidence_levels=(0.80, 0.90, 0.95)):
        est = np.asarray(self.est); se = np.asarray(self.se); k = np.asarray(self.k)
        E = float(true_error)
        n = len(est)
        mc_var = est.var(ddof=1)
        mc_sd = np.sqrt(mc_var)
        nz = se > 0
        T = (est[nz] - E) / se[nz]
        row = {
            'n_reps': n,
            'share_zero_var': 1 - nz.mean(),
            'mean_k': k.mean(),
            'var_ratio': np.mean(se ** 2) / mc_var if mc_var > 0 else np.nan,
            'se_mean_over_mc_sd': se.mean() / mc_sd if mc_sd > 0 else np.nan,
            'corr_est_se': np.corrcoef(est, se)[0, 1] if se.std() > 0 and est.std() > 0 else np.nan,
        }
        for q in (1, 5, 10, 20):
            row[f'T_q{q:02d}'] = np.percentile(T, q) if T.size else np.nan
        for cl in confidence_levels:
            z = norm.ppf(cl); tag = f'_{int(round(cl * 100))}'
            cov = np.mean(E <= est + z * se)
            row['cov_hh' + tag] = cov
            row['cov_hh_nonzero' + tag] = np.mean(E <= est[nz] + z * se[nz]) if nz.any() else np.nan
            row['cov_oracle' + tag] = np.mean(E <= est + z * mc_sd)
            row['p_T_below_minus_z' + tag] = np.mean(T < -z) if T.size else np.nan
            row['mc_se_cov_hh' + tag] = np.sqrt(cov * (1 - cov) / n)
        return row
