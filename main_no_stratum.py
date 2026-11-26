"""
Revision task A1: run the HH bound WITHOUT the certainty (exhaustive) stratum
on the 108 main-grid populations (NO_STRATUM_SIMULATION_SETTINGS in config.py).

Same logic as main.py, but: (1) the design is hv_selection="no_certainty_stratum"
with systematic selection that keeps repeated hits, (2) each cell reuses the
seed of the matching HH cell of the main run (seed_reference), (3) results go
to results/no_certainty_stratum/ so the published results_*.xlsx files are
never overwritten, (4) the metrics sheet gets a `design` column and the
number of distinct items per replication (real_n counts selections).

Run from the MUS_Article folder:
    python main_no_stratum.py
"""

from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd
from tqdm import tqdm

from config import *
import simulation.run_sim as run_sim
from simulation.run_sim import Simulation
from create_population.import_population import import_population

DESIGN = "no_certainty_stratum"
NO_STRATUM_RESULTS_DIR = RESULTS_DIR / DESIGN


def _population_id(population_config: dict) -> str:
    return (
        f"{population_config['BV_pop']}_F{population_config['f_target']}"
        f"_C{population_config['corr_target']}_R{population_config['r_target']}"
    )


def _add_design_columns(simulation: Simulation) -> None:
    """Add `design` and distinct-item counts (per sample_size x CL cell) to the metrics."""
    distinct = (
        simulation.results
        .groupby(["sample_size", "confidence_level"])["distinct_items"]
        .agg(["mean", "min", "max"])
        .rename(columns={"mean": "Distinct items Mean",
                         "min": "Distinct items Min",
                         "max": "Distinct items Max"})
        .reset_index()
    )
    metrics = simulation.metrics_df.merge(distinct, on=["sample_size", "confidence_level"],
                                          how="left", validate="one_to_one")
    metrics.insert(0, "design", DESIGN)
    simulation.metrics_df = metrics


def _run_one_population(population_config: dict, population: pd.DataFrame) -> str:
    # Set inside the worker: on Windows workers re-import modules, so a
    # parent-process override of run_sim.RESULTS_DIR would not reach them.
    NO_STRATUM_RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    run_sim.RESULTS_DIR = NO_STRATUM_RESULTS_DIR

    simulation = Simulation(
        population_ID=_population_id(population_config),
        population=population,
        simulation_config=NO_STRATUM_SIMULATION_SETTINGS,
    )
    simulation.run()
    _add_design_columns(simulation)
    return simulation.export()


def main(max_workers: int | None = None):
    if any(NO_STRATUM_RESULTS_DIR.glob("results_BV_*.xlsx")):
        raise SystemExit(f"{NO_STRATUM_RESULTS_DIR} already has results; refusing to overwrite. Move or delete them first.")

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
        for r_target in POPULATION_CONFIGS["r_target"]
    ]

    print(f"Loading {len(population_configs)} populations...")
    populations = [import_population(**cfg) for cfg in population_configs]

    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = {
            executor.submit(_run_one_population, cfg, pop): cfg
            for cfg, pop in zip(population_configs, populations)
        }
        for future in tqdm(
            as_completed(futures),
            total=len(futures),
            desc="Processing populations",
        ):
            cfg = futures[future]
            try:
                path = future.result()
                print(f"Finished {_population_id(cfg)} -> {path}")
            except Exception:
                print(f"Population config {cfg} FAILED:")
                raise


if __name__ == "__main__":
    main()
