"""
metrics.py
----------
Compute diagnostic metrics from simulation results.

Public API
----------
other_metrics(results, method, iterations, AE_true, SE_true,
              BV, pop, z_score, n)
    -> tuple[float, float, float, float, float]

build_metrics_row(param_identifier, method,
                  AE_true, Bias_AE, SE_true, accuracy_true,
                  Bias_SE, SE_of_SE, accuracy_of_SE,
                  coverage, inconclusive, needed_n, formula_n, skew)
    -> dict
"""

import numpy as np
import pandas as pd
import math
from scipy.stats import norm, beta as beta_dist, gamma as gamma_dist

# ---------------------------------------------------------------------------
# Module-level constant – kept here so callers can override if needed.
# ---------------------------------------------------------------------------
def get_EF(cl):
    if cl == 0.8:
        return 1.3
    elif cl == 0.9:
        return 1.5
    elif cl == 0.95:
        return 1.6
    else:
        return None

def sample_size_poisson_stringer(BV: float, AE: float, TE: float, cl: float):
    EF = get_EF(cl)
    if TE <= AE * EF:
        return np.nan
    else:
        basic_rf = gamma_dist.ppf(q=cl, a=1, scale=1)
        formula_n = (BV*basic_rf)/(TE-(AE*EF))
        return math.ceil(formula_n) 
    

def sample_size_binomial_stringer(BV: float, AE: float, TE: float, cl: float):
    EF = get_EF(cl)
    if TE <= AE * EF:
        return np.nan
    else:
        formula_n = np.log(1-cl) / np.log(1 - (TE / BV) + (AE/BV * EF))
        return math.ceil(formula_n) 


def sample_size_HH(BV: float, z_score: float, TE: float, std: float, AE: float):
    formula_n = ((z_score*BV*std)/(TE-AE))**2 
    return math.ceil(formula_n) 


def calculate_n_from_formula(bound_estimator, **kwargs):
    estimators = {
        "HH": sample_size_HH,
        "Poisson_Stringer": sample_size_poisson_stringer,
        "Binomial_Stringer": sample_size_binomial_stringer,
    }

    try:
        estimator = estimators[bound_estimator]
    except KeyError:
        raise ValueError(f"Unknown bound estimator: {bound_estimator}")

    return estimator(**kwargs)