"""
Revision task A2: HH sample planning with an imposed minimum sample size,
n = max(n_min, formula n), for the variants in HH_MIN_N_PLANNING_VARIANTS
(config.py): n_min = 100 at 80/90/95% and n_min = 150 at 95%.

Only HH and the anticipated_error sweep are run, on the populations below
materiality (r_target 0.2% and 1%), as in run_sensitivity_analysis.py. Each
cell keeps its original seed, so cells where the formula already gave at
least n_min reproduce the earlier planning results exactly.

Output: results/sensitivity_analysis_results_HH_min_n.xlsx (sheet "metrics",
with an extra `n_min` column). Earlier planning workbooks are not touched.

Run from the MUS_Article folder:
    python run_sensitivity_min_n.py
"""

from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd
from tqdm import tqdm

from config import *
from simulation.sample_planning_analysis import Simulation
from create_population.import_population import import_population

OUTPUT_PATH = RESULTS_DIR / "sensitivity_analysis_results_HH_min_n.xlsx"


def _population_id(population_config: dict) -> str:
    return (
        f"{population_config['BV_pop']}_F{population_config['f_target']}"
        f"_C{population_config['corr_target']}_R{population_config['r_target']}"
    )


def _run_one(population_config: dict, population: pd.DataFrame, variant: dict) -> pd.DataFrame:
    simulation = Simulation(
        population_ID=_population_id(population_config),
        population=population,
        simulation_config=variant["settings"],
    )
    simulation.run()

    metrics = simulation.metrics_df
    metrics["n_min"] = variant["n_min"]
    metrics["BV_pop"] = population_config["BV_pop"]
    metrics["f_target"] = population_config["f_target"]
    metrics["corr_target"] = population_config["corr_target"]
    metrics["r_target"] = population_config["r_target"]
    return metrics


def main(max_workers: int | None = None):
    if OUTPUT_PATH.exists():
        raise SystemExit(f"{OUTPUT_PATH} already exists; refusing to overwrite. Move or delete it first.")

    population_configs = [
        {
            "BV_pop": bv_nr,
            "f_target": f_target,
            "corr_target": corr_target,
            "r_target": r_target,
        }
        for bv_nr in POPULATION_CONFIGS["BV_pop"]
        for f_target in POPULATION_CONFIGS["f_target"]
        for corr_target in POPULATION_CONFIGS["corr_target"]
        for r_target in [0.002, 0.01]  # configs below materiality, as in run_sensitivity_analysis.py
    ]

    print(f"Loading {len(population_configs)} populations...")
    populations = [import_population(**cfg) for cfg in population_configs]

    metrics_frames = []
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = {
            executor.submit(_run_one, cfg, pop, variant): (cfg, variant["n_min"])
            for variant in HH_MIN_N_PLANNING_VARIANTS
            for cfg, pop in zip(population_configs, populations)
        }
        for future in tqdm(as_completed(futures), total=len(futures), desc="Processing populations"):
            cfg, n_min = futures[future]
            try:
                metrics_frames.append(future.result())
            except Exception:
                print(f"Population config {cfg} (n_min={n_min}) FAILED:")
                raise

    key_cols = ["n_min", "Population ID", "confidence_level", "anticipated_error_perc"]
    metrics = (pd.concat(metrics_frames, ignore_index=True)
               .sort_values(key_cols).reset_index(drop=True))

    with pd.ExcelWriter(OUTPUT_PATH, engine="xlsxwriter") as writer:
        metrics.to_excel(writer, sheet_name="metrics", index=False)

    print(f"Exported -> {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
