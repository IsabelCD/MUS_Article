"""
Generate error populations for additional r_target values WITHOUT touching the
published clean_data/simulated_error_populations.xlsx.

Reuses create_population.simulate_errors unchanged: only its R_LEVELS and
OUTPUT_FILE module constants are overridden before main() runs. Input is the
existing, unchanged clean_data/book_value_populations.xlsx.

simulate_errors.main() uses one random stream shared by every combination, so
the new populations depend on the ORDER of EXTRA_R_LEVELS; keep it fixed.
"""

import sys
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parents[1]))
from config import DATA_DIR
from create_population import simulate_errors as se

EXTRA_R_LEVELS = [0.018, 0.0195, 0.0205, 0.022]
EXTRA_OUTPUT_FILE = DATA_DIR / "simulated_error_populations_extra_r.xlsx"


def main(output_file: Path = EXTRA_OUTPUT_FILE) -> None:
    output_file = Path(output_file)
    if output_file.resolve() == (DATA_DIR / "simulated_error_populations.xlsx").resolve():
        raise SystemExit("Refusing to write over the published simulated_error_populations.xlsx.")
    if output_file.exists():
        raise SystemExit(f"{output_file} already exists; refusing to overwrite. Move or delete it first.")

    se.R_LEVELS = EXTRA_R_LEVELS
    se.OUTPUT_FILE = output_file
    se.main()


if __name__ == "__main__":
    main()
