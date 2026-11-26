"""
diagnostics_from_results.py
---------------------------
Undercoverage diagnostics for the Revised MUS (HH) bound (reviewer R1,
point 5), rebuilt from the per-replication results already saved by the
main simulation, without rerunning it.

Inputs
    results/results_BV_*.xlsx           (main grid, 108 populations)
    results/extra_r/results_BV_*.xlsx   (near-materiality grid, 108 populations)

For every population x sample_size x confidence_level cell, each HH
replication is passed to mus_diagnostics.DiagnosticAccumulator as

    est = EE_pred                         estimated total error (includes EEe)
    se  = (ULE_HH - EE_pred) / z          raw HH standard error, before the
                                          fallback rule: BVs * sd(E/BV) / sqrt(ns)
                                          (ULE_HH - EE_pred is the margin d = z*se)
    k   = number_errors                   sampled items with error in the
                                          non-certainty stratum

with z = norm.ppf(confidence_level). Each confidence level has its own
10 000 replications in the main simulation (the seed depends on the
combination index), so each cell is summarised at its own level only.

Output
    results/diagnostics_by_cell.csv     one row per population x n x CL

Run from the MUS_Article folder:
    python run_diagnostics.py
    python run_diagnostics.py --no-stratum   (revision task A1: reads
        results/no_certainty_stratum/, writes
        results/no_certainty_stratum/diagnostics_by_cell_no_stratum.csv;
        there Ee = 0 and k counts selections with error)
"""

import re
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd
from scipy.stats import norm
from tqdm import tqdm

from config import RESULTS_DIR
from simulation.mus_diagnostics import DiagnosticAccumulator


FILE_PATTERN = re.compile(
    r"^results_(BV_\d+pct_above_SI)_F([\d.]+)_C([\d.]+)_R([\d.]+)\.xlsx$"
)
SOURCES = {
    "main": RESULTS_DIR,
    "extra_r": RESULTS_DIR / "extra_r",
}
RESULTS_SHEET = "results (€)"
METRICS_SHEET = "metrics"
RESULT_COLS = ["sample_size", "confidence_level", "bound_estimator",
               "EE_pred", "ULE_HH", "number_errors"]
OUTPUT_PATH = RESULTS_DIR / "diagnostics_by_cell.csv"


def population_keys(path: Path) -> dict:
    """Parse BV_pop, f_target, corr_target, r_target from the file name."""
    match = FILE_PATTERN.match(path.name)
    if match is None:
        raise ValueError(f"Unexpected results file name: {path.name}")
    bv_pop, f_target, corr_target, r_target = match.groups()
    return {
        "BV_pop": bv_pop,
        "f_target": float(f_target),
        "corr_target": float(corr_target),
        "r_target": float(r_target),
    }


def process_file(path: Path, source: str) -> list[dict]:
    """Return one diagnostics row per (sample_size, confidence_level) for one population."""
    keys = population_keys(path)

    results = pd.read_excel(path, sheet_name=RESULTS_SHEET, usecols=RESULT_COLS)
    metrics = pd.read_excel(path, sheet_name=METRICS_SHEET)

    true_error = metrics["Population Error Amount"].unique()
    if len(true_error) != 1:
        raise ValueError(f"{path.name}: expected one Population Error Amount, got {true_error}")
    true_error = float(true_error[0])

    hh = results[results["bound_estimator"] == "HH"]

    rows = []
    for (sample_size, cl), cell in hh.groupby(["sample_size", "confidence_level"]):
        z = norm.ppf(cl)
        acc = DiagnosticAccumulator()
        for est, ule_hh, k in zip(cell["EE_pred"], cell["ULE_HH"], cell["number_errors"]):
            acc.add(est=est, se=(ule_hh - est) / z, k=k)

        row = acc.summarise(true_error=true_error, confidence_levels=(cl,))
        row.update(
            source=source,
            **keys,
            sample_size=int(sample_size),
            confidence_level=float(cl),
        )
        rows.append(row)
    return rows


def main(max_workers: int | None = None,
         sources: dict[str, Path] | None = None,
         output_path: Path | None = None) -> Path:
    """
    `sources` maps a source label to a results folder and `output_path` is
    the CSV to write; both default to the main + extra_r grids and
    results/diagnostics_by_cell.csv.
    """
    sources = SOURCES if sources is None else sources
    output_path = OUTPUT_PATH if output_path is None else Path(output_path)

    jobs = [
        (path, source)
        for source, folder in sources.items()
        for path in sorted(folder.glob("results_BV_*.xlsx"))
    ]
    if not jobs:
        raise FileNotFoundError(f"No results_BV_*.xlsx files found in {list(sources.values())}")
    print(f"Processing {len(jobs)} results files...")

    rows = []
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = {executor.submit(process_file, path, source): path for path, source in jobs}
        for future in tqdm(as_completed(futures), total=len(futures), desc="Diagnostics"):
            rows.extend(future.result())

    key_cols = ["source", "BV_pop", "f_target", "corr_target", "r_target",
                "sample_size", "confidence_level"]
    df = pd.DataFrame(rows)
    df = df[key_cols + [c for c in df.columns if c not in key_cols]]
    df = df.sort_values(key_cols).reset_index(drop=True)
    df.to_csv(output_path, index=False)
    print(f"Exported -> {output_path}")
    return output_path
