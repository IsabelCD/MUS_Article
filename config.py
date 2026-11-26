from pathlib import Path
import pandas as pd

RANDOM_SEED = 120

PROJECT_ROOT = Path(__file__).resolve().parent

RESULTS_DIR = PROJECT_ROOT / "results"
RESULTS_DIR.mkdir(exist_ok=True)

DATA_DIR = PROJECT_ROOT / "clean_data"
DOCS_DIR = PROJECT_ROOT / "docs"

# Configuration of population
POPULATION_CONFIGS  = {
    "BV_pop": ["BV_5pct_above_SI", "BV_15pct_above_SI", "BV_30pct_above_SI"],
    "f_target": [0.05, 0.20, 0.50],
    "corr_target": [0.10, 0.25, 0.50],
    "r_target": [0.002, 0.01, 0.03, 0.04]
}

# Configuration for each sampling method
SIMULATION_SETTINGS = {
    "sample_sizes": [30, 65, 100, 150, 200],
    "CL": [0.80, 0.90, 0.95],
    "iterations": 10_000,
    "seed": 120,
    "TE_perc": 0.02,
    "configurations": [
        {
            "method": "MUS",
            "hv_selection": "nothing",
            "selection_type": "systematic_sampling",
            "bound_estimator": "Poisson_Stringer",
        },
        {
            "method": "MUS",
            "hv_selection": "nothing",
            "selection_type": "systematic_sampling",
            "bound_estimator": "Binomial_Stringer",
        },
        {
            "method": "MUS",
            "hv_selection": "nothing",
            "selection_type": "systematic_sampling",
            "bound_estimator": "Moment_jfa_inventory",
        },
        {
            "method": "MUS",
            "hv_selection": "iterative",
            "selection_type": "systematic_sampling",
            "bound_estimator": "HH",
        },
        # {
        #     "method": "MUS",
        #     "hv_selection": "iterative",
        #     "selection_type": "systematic_sampling",
        #     "bound_estimator": "Mod_HH",
        # },
    ],
    }


# Revision task A1: HH without the certainty (exhaustive) stratum.
# Systematic MUS over the whole population with SI = Y/n; items with BV > SI
# can be hit more than once and every hit is projected normally. Seeds follow
# `seed_reference`, i.e. each cell uses the same random_state as the matching
# HH cell of the main SIMULATION_SETTINGS run (same permutation and start draw).
NO_STRATUM_SIMULATION_SETTINGS = {
    "sample_sizes": [100, 150, 200],
    "CL": [0.80, 0.90, 0.95],
    "iterations": SIMULATION_SETTINGS["iterations"],  # part of the seed formula: must match the main run
    "seed": SIMULATION_SETTINGS["seed"],
    "TE_perc": 0.02,
    "configurations": [
        {
            "method": "MUS",
            "hv_selection": "no_certainty_stratum",
            "selection_type": "systematic_sampling_repeats",
            "bound_estimator": "HH",
        },
    ],
    "seed_reference": {
        "config_position": 3,  # position of HH in SIMULATION_SETTINGS["configurations"]
        "sample_sizes": SIMULATION_SETTINGS["sample_sizes"],
        "CL": SIMULATION_SETTINGS["CL"],
    },
    }
assert SIMULATION_SETTINGS["configurations"][
    NO_STRATUM_SIMULATION_SETTINGS["seed_reference"]["config_position"]
]["bound_estimator"] == "HH", "seed_reference.config_position must point to the HH configuration"


SAMPLE_PLANNING_SIMULATION_SETTINGS = {
    "anticipated_errors": [0.7, 0.85, 1, 1.15, 1.3], 
    "anticipated_stds": [0.7, 0.85, 1.15, 1.3],
    "sample_size_combinations": [
        {
            "anticipated_error_perc": 0.7,
            "anticipated_std": 0.7,
        },
        {
            "anticipated_error_perc": 0.85,
            "anticipated_std": 0.85,
        },
        {
            "anticipated_error_perc": 1.15,
            "anticipated_std": 1.15,
        },
        {
            "anticipated_error_perc": 1.3,
            "anticipated_std": 1.3,
        },
        {
            "anticipated_error_perc": 1.3,
            "anticipated_std": 0.7,
        },
        {
            "anticipated_error_perc": 0.7,
            "anticipated_std": 1.3,
        },

    ],
    "CL": [0.80, 0.90, 0.95],
    "iterations": 10_000,
    "seed": 120,
    "TE_perc": 0.02,
    "configurations": [
        {
            "method": "MUS",
            "hv_selection": "nothing",
            "selection_type": "systematic_sampling",
            "bound_estimator": "Poisson_Stringer",
        },
        {
            "method": "MUS",
            "hv_selection": "nothing",
            "selection_type": "systematic_sampling",
            "bound_estimator": "Binomial_Stringer",
        },
        {
            "method": "MUS",
            "hv_selection": "iterative",
            "selection_type": "systematic_sampling",
            "bound_estimator": "HH",
        },
    ],
    }


# Revision task A2: HH planning with an imposed minimum sample size,
# n = max(minimum, formula n). Only HH and the anticipated_error sweep run;
# `run_filter` skips every other cell but still advances the combination
# index, so each cell keeps the seed it had in the planning run above.
# `min_sample_size_by_cl` overrides the default minimum of 30 per CL.
HH_MIN_N_PLANNING_VARIANTS = [
    {
        "n_min": 100,
        "settings": SAMPLE_PLANNING_SIMULATION_SETTINGS | {
            "min_sample_size_by_cl": {0.80: 100, 0.90: 100, 0.95: 100},
            "run_filter": {"bound_estimator": ["HH"], "sweep": ["anticipated_error"]},
        },
    },
    {
        "n_min": 150,
        "settings": SAMPLE_PLANNING_SIMULATION_SETTINGS | {
            "min_sample_size_by_cl": {0.95: 150},
            "run_filter": {"bound_estimator": ["HH"], "sweep": ["anticipated_error"],
                           "confidence_level": [0.95]},
        },
    },
]
