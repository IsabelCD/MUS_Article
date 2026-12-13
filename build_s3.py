"""
Build the six files of S3 Appendix from the outputs of the other steps (see
README, step 13).

Inputs (results/ is written by the earlier steps):
    results/main_simulation_results.xlsx                                  step 6
    results/extra_r/extra_simulation_results.xlsx                         step 6
    results/no_certainty_stratum/no_certainty_stratum_simulation_results.xlsx  step 6
    results/diagnostics_by_cell.csv                                       step 7
    results/no_certainty_stratum/diagnostics_by_cell_no_stratum.csv       step 9
    results/sensitivity_analysis_results.xlsx                             step 10
    results/sensitivity_analysis_results_HH_min_n.xlsx                    step 11
    clean_data/simulated_error_populations*.xlsx                          steps 2, 3

Output: deposit/S3/*.csv. The simulation metrics are not recomputed: only
columns are added or reshaped. The population descriptions are computed here.

Run from the MUS_Article folder:
    python build_s3.py
"""

from itertools import product

import numpy as np
import pandas as pd

from config import POPULATION_CONFIGS, PROJECT_ROOT, RESULTS_DIR, SIMULATION_SETTINGS
from create_population.import_population import import_population

OUT_DIR = PROJECT_ROOT / "deposit" / "S3"
TE_PERC = SIMULATION_SETTINGS["TE_perc"]

CELL_KEYS = ["BV_pop", "f_target", "corr_target", "r_target", "sample_size", "confidence_level"]

# Columns of the HH metrics attached to each diagnostic cell.
DIAGNOSTIC_DECISION_COLUMNS = [
    "Coverage (rule NOT applied)", "Rate rule applied", "Coverage",
    "Incorrect Acceptance", "Correct Acceptance",
]

# Per-CL diagnostic columns (suffix _80, _90, _95) collapsed into one column.
DIAGNOSTIC_CL_COLUMNS = ["cov_hh", "cov_hh_nonzero", "cov_oracle", "p_T_below_minus_z", "mc_se_cov_hh"]


def _with_grid_and_side(metrics: pd.DataFrame, grid: str) -> pd.DataFrame:
    """Prepend `grid` and `side` (population below or above TE)."""
    side = metrics["r_target"].lt(TE_PERC).map({True: "below", False: "above"})
    out = metrics.copy()
    out.insert(0, "side", side)
    out.insert(0, "grid", grid)
    return out


def _read_metrics(path) -> pd.DataFrame:
    return pd.read_excel(path, sheet_name="metrics")


def build_cell_level() -> dict[str, pd.DataFrame]:
    main = _with_grid_and_side(_read_metrics(RESULTS_DIR / "main_simulation_results.xlsx"), "main")
    near = _with_grid_and_side(
        _read_metrics(RESULTS_DIR / "extra_r" / "extra_simulation_results.xlsx"), "close_to_materiality")
    no_stratum = _with_grid_and_side(
        _read_metrics(RESULTS_DIR / "no_certainty_stratum" / "no_certainty_stratum_simulation_results.xlsx"),
        "main")
    return {
        "S3_main_simulation_cell_level.csv": main,
        "S3_near_materiality_cell_level.csv": near,
        "S3_no_exhaustive_stratum_cell_level.csv": no_stratum,
    }


def _collapse_cl_columns(diag: pd.DataFrame) -> pd.DataFrame:
    """Keep, for each cell, the per-CL diagnostic columns of its own confidence level."""
    diag = diag.copy()
    suffix = diag["confidence_level"].map(lambda cl: str(round(cl * 100)))
    for col in DIAGNOSTIC_CL_COLUMNS:
        diag[col] = [diag.at[i, f"{col}_{s}"] for i, s in zip(diag.index, suffix)]
    wide = [f"{c}_{s}" for c in DIAGNOSTIC_CL_COLUMNS for s in ("80", "90", "95")]
    return diag.drop(columns=wide)


def _hh_decisions(metrics: pd.DataFrame) -> pd.DataFrame:
    hh = metrics[metrics["bound_estimator"] == "HH"]
    return hh[CELL_KEYS + DIAGNOSTIC_DECISION_COLUMNS]


def build_diagnostic(cell_level: dict[str, pd.DataFrame]) -> pd.DataFrame:
    main_diag = _collapse_cl_columns(pd.read_csv(RESULTS_DIR / "diagnostics_by_cell.csv"))
    main_diag["BV_pop"] = main_diag["BV_pop"].str.extract(r"^BV_(\d+pct)_above_SI$", expand=False)
    main_diag["grid"] = main_diag["source"].map({"main": "main", "extra_r": "close_to_materiality"})
    main_diag["design"] = "with_exhaustive_stratum"

    no_diag = _collapse_cl_columns(
        pd.read_csv(RESULTS_DIR / "no_certainty_stratum" / "diagnostics_by_cell_no_stratum.csv"))
    no_diag["grid"] = "main"
    no_diag["design"] = "no_exhaustive_stratum"   # BV_pop keeps the long code here

    decisions_with = pd.concat([
        _hh_decisions(cell_level["S3_main_simulation_cell_level.csv"]).assign(grid="main"),
        _hh_decisions(cell_level["S3_near_materiality_cell_level.csv"]).assign(grid="close_to_materiality"),
    ])
    keys = ["grid"] + CELL_KEYS
    with_stratum = main_diag.merge(decisions_with, on=keys, how="left", validate="one_to_one")
    # The decision columns are attached to the proposed design only (Table 8);
    # for the run without the stratum they are in the no-stratum file itself.
    without = no_diag.assign(**{c: float("nan") for c in DIAGNOSTIC_DECISION_COLUMNS})

    diag = pd.concat([with_stratum, without], ignore_index=True)
    first = ["design", "grid"] + CELL_KEYS + ["n_reps"]
    rest = [c for c in diag.columns if c not in first and c != "source"]
    order = first + [c for c in rest if c not in DIAGNOSTIC_DECISION_COLUMNS
                     and c not in DIAGNOSTIC_CL_COLUMNS] + DIAGNOSTIC_CL_COLUMNS + DIAGNOSTIC_DECISION_COLUMNS
    return diag[order]


def build_planning() -> pd.DataFrame:
    """Steps 10 and 11 stacked. The planning scripts collect populations in the
    order the workers finish, so rows and the position of the all-blank columns
    vary between runs; both are fixed here."""
    population_keys = ["BV_pop", "f_target", "corr_target", "r_target"]
    frames = []
    for name in ("sensitivity_analysis_results.xlsx", "sensitivity_analysis_results_HH_min_n.xlsx"):
        frame = _read_metrics(RESULTS_DIR / name)
        frames.append(frame.sort_values(population_keys, kind="stable"))
    planning = pd.concat(frames, ignore_index=True)
    columns = [c for c in planning.columns if c not in population_keys] + population_keys
    return planning[columns]


POPULATION_GRIDS = {
    "main": ("simulated_error_populations.xlsx", POPULATION_CONFIGS["r_target"]),
    "close_to_materiality": ("simulated_error_populations_extra_r.xlsx", [0.018, 0.0195, 0.0205, 0.022]),
}
# A taint counts as one when it is within 1e-5 of one (one item in the main grid
# has a taint of 0.999992 and is counted, as in Table 2).
TAINT_ONE_TOLERANCE = 1e-5


def _describe_population(population: pd.DataFrame, grid: str, r_target: float) -> dict:
    Y, E = population["BV"].sum(), population["E"].sum()
    R = E / Y
    row = {
        "Population Book Value": Y,
        "Population Error Amount": E,
        "realised_R": R,
        "realised_corr": np.corrcoef(population["BV"], population["E"])[0, 1],
        "n_items_taint_1": np.nan,
        "share_misstated_items_taint_1": np.nan,
        "sigma_unweighted": np.nan,
        "sigma_weighted": np.nan,
    }
    if grid == "main":
        n_one = int((population["ER"] >= 1 - TAINT_ONE_TOLERANCE).sum())
        row["n_items_taint_1"] = n_one
        row["share_misstated_items_taint_1"] = n_one / int((population["E"] != 0).sum())
        if r_target < TE_PERC:
            row["sigma_unweighted"] = population["ER"].std(ddof=1)
            row["sigma_weighted"] = np.sqrt(np.sum(population["BV"] / Y * (population["ER"] - R) ** 2))
    return row


def build_populations() -> pd.DataFrame:
    """One row per population of both grids (Table 2 and the planning inputs)."""
    rows = []
    for grid, (file, r_targets) in POPULATION_GRIDS.items():
        for bv_pop, f, c, r in product(POPULATION_CONFIGS["BV_pop"], POPULATION_CONFIGS["f_target"],
                                       POPULATION_CONFIGS["corr_target"], r_targets):
            population = import_population(bv_pop, f, c, r, file=file)
            rows.append({
                "grid": grid,
                "BV_pop": bv_pop.split("_")[1],
                "f_target": f, "corr_target": c, "r_target": r,
                "Population ID": f"{bv_pop}_F{f}_C{c}_R{r}",
                **_describe_population(population, grid, r),
            })
    out = pd.DataFrame(rows)
    out["grid"] = pd.Categorical(out["grid"], categories=list(POPULATION_GRIDS), ordered=True)
    out = out.sort_values(["grid", "BV_pop", "f_target", "corr_target", "r_target"], ignore_index=True)
    out["grid"] = out["grid"].astype(str)
    return out


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    files = build_cell_level()
    files["S3_diagnostic_cell_level.csv"] = build_diagnostic(files)
    files["S3_planning_analysis_cell_level.csv"] = build_planning()
    files["S3_populations.csv"] = build_populations()
    for name, frame in files.items():
        frame.to_csv(OUT_DIR / name, index=False)
        print(f"{name}: {frame.shape[0]} rows, {frame.shape[1]} columns")


if __name__ == "__main__":
    main()
