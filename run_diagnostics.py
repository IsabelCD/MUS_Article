import argparse

from config import RESULTS_DIR
from simulation.diagnostics_from_results import main

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="HH undercoverage diagnostics by cell.")
    parser.add_argument(
        "--no-stratum",
        action="store_true",
        help="Use the revision task A1 results (results/no_certainty_stratum/) instead of the main + extra_r grids.",
    )
    args = parser.parse_args()

    if args.no_stratum:
        folder = RESULTS_DIR / "no_certainty_stratum"
        main(sources={"no_certainty_stratum": folder},
             output_path=folder / "diagnostics_by_cell_no_stratum.csv")
    else:
        main()
