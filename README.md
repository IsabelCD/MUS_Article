# MUS Sampling Simulation

This project studies the precision of monetary unit sampling (MUS) audit
bounds through Monte Carlo simulation, using synthetic audit populations with
injected errors of known frequency, correlation, and total rate. It compares
the Revised MUS bound (Hansen-Hurwitz, `HH`, with a certainty stratum) with
the Poisson and Binomial Stringer bounds and a Cornish-Fisher moment bound,
under one shared sampling and error-projection pipeline.

Besides the main simulation, the repository contains the analyses added
during the review of the article:

- a near-materiality grid (error rates close to the 2% materiality);
- undercoverage diagnostics for the `HH` bound;
- `HH` without the certainty stratum (task A1);
- `HH` sample-size planning with an imposed minimum sample size (task A2).

The [Workflow](#workflow) section lists every analysis in the order in which
it should be run.

## Project structure

```text
.
|-- config.py                        Paths, population grid and simulation settings
|-- requirements.txt                 Pinned Python dependencies
|-- main.py                          Main simulation (main grid)
|-- main_extra_r.py                  Main simulation on the near-materiality grid
|-- main_no_stratum.py               Task A1: HH without the certainty stratum
|-- run_diagnostics.py               HH undercoverage diagnostics
|-- run_sensitivity_analysis.py      Sample-size planning analysis
|-- run_sensitivity_min_n.py         Task A2: HH planning with a minimum sample size
|-- build_s3.py                      Builds the S3 Appendix CSV files (step 13)
|-- CITATION.cff                     Citation metadata
|-- clean_data/                      Source and generated population workbooks (not tracked by git)
|-- create_population/
|   |-- simulate_book_values.py      Builds the three book-value variants
|   |-- simulate_errors.py           Injects errors (main grid)
|   |-- simulate_errors_extra_r.py   Injects errors (near-materiality grid)
|   `-- import_population.py         Loads one population as a simulation-ready frame
|-- simulation/
|   |-- inclusion_probability.py     Certainty-stratum (HV) assignment
|   |-- selection.py                 PPS systematic sample selection
|   |-- sample.py                    One sample draw: selection, projection, bound
|   |-- precision_estimation.py      Precision/bound estimators
|   |-- sample_size_calculation.py   Analytical sample-size formulas
|   |-- run_sim.py                   Monte Carlo orchestration (main simulations)
|   |-- sample_planning_analysis.py  Monte Carlo orchestration (planning analyses)
|   |-- mus_diagnostics.py           Diagnostic accumulator for the HH bound
|   |-- diagnostics_from_results.py  Builds the diagnostics from saved results
|   `-- aggregate_metrics.py         Aggregates metrics across populations
|-- testing/                         Export, diagnostic and reporting notebooks
|-- results/                         Generated workbooks (not tracked by git)
|   |-- extra_r/                     Near-materiality grid
|   `-- no_certainty_stratum/        Task A1
`-- deposit/S3/                      S3 Appendix CSV files (not tracked by git)
```

## Requirements

- Python 3.12 (the results were produced with Python 3.12.10).
- The dependencies pinned in `requirements.txt` (among others NumPy 2.4.3,
  SciPy 1.17.1, pandas 3.0.1, scikit-learn 1.8.0).
- The population workbooks under `clean_data/` (see steps 1 to 3 of the
  [Workflow](#workflow)).

### Windows

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

### macOS or Linux

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

Run every command from the repository root (the folder that contains
`config.py`). The scripts import `config` and the `simulation` package, so
they must be started from that folder, e.g. `python main.py`, not from inside
a subfolder. The notebooks in `testing/` add the repository root to the import
path themselves.

## Workflow

| Step | Analysis | Command | Main output | Needs |
|---|---|---|---|---|
| 1 | Book-value variants | `python create_population/simulate_book_values.py` | `clean_data/book_value_populations.xlsx` | `clean_data/first_book_value_population.xlsx` |
| 2 | Error populations, main grid | `python create_population/simulate_errors.py` | `clean_data/simulated_error_populations.xlsx` | 1 |
| 3 | Error populations, near-materiality grid | `python create_population/simulate_errors_extra_r.py` | `clean_data/simulated_error_populations_extra_r.xlsx` | 1 |
| 4 | Main simulation | `python main.py` | `results/results_<population>.xlsx` | 2 |
| 5 | Near-materiality simulation | `python main_extra_r.py` | `results/extra_r/results_<population>.xlsx` | 3 |
| 6 | Combine the per-population results | `testing/export_main.ipynb` | one combined workbook per grid | 4, 5, 8 |
| 7 | HH undercoverage diagnostics | `python run_diagnostics.py` | `results/diagnostics_by_cell.csv` | 4, 5 |
| 8 | Task A1: HH without the certainty stratum | `python main_no_stratum.py` | `results/no_certainty_stratum/results_<population>.xlsx` | 2 |
| 9 | Task A1 diagnostics | `python run_diagnostics.py --no-stratum` | `results/no_certainty_stratum/diagnostics_by_cell_no_stratum.csv` | 8 |
| 10 | Sample-size planning | `python run_sensitivity_analysis.py` | `results/sensitivity_analysis_results.xlsx` | 2 |
| 11 | Task A2: HH planning with a minimum sample size | `python run_sensitivity_min_n.py` | `results/sensitivity_analysis_results_HH_min_n.xlsx` | 2 |
| 12 | Population and taint descriptions | `testing/population_info.ipynb`, `testing/taint_info.ipynb` | `results/population_info.xlsx`, `results/taint_data.xlsx` | 1, 2 |
| 13 | S3 Appendix tables | `python build_s3.py` | `deposit/S3/*.csv` (6 files) | 2, 3, 6, 7, 9, 10, 11 |

Steps 1 to 3 only need to be run to regenerate the populations; the
generated workbooks are published separately (see
[Populations](#populations)). Steps 4, 5, 8, 10 and 11 only need the
populations and are independent of each other. Step 7 needs the results of
steps 4 and 5, and step 9 the results of step 8. Tasks A1 and A2 are paired
with the main simulation and the planning analysis through their seeds, not
through their files (see [Reproducibility](#reproducibility)).

The simulation scripts run one population per worker process
(`ProcessPoolExecutor`, all logical cores by default; `main(max_workers=N)`
limits it). The full main simulation and the planning analysis take hours.

## Populations

The generated populations are published as a dataset:
Couto Dias, I., & S Coelho, P. (2026). Simulated audit-sampling populations
for a MUS precision-bound comparison study [Data set]. Zenodo.
https://doi.org/10.5281/zenodo.23035292

1. **`clean_data/first_book_value_population.xlsx`** is a real accounting
   population of 5030 items drawn from operations co-financed by a European
   cohesion fund. It has been anonymised: all monetary variables were
   multiplied by a constant, so the underlying amounts cannot be recovered,
   and neither the Member State nor the year is disclosed. Using a real
   population keeps the shape of the book-value distribution, in particular
   its skewness, close to audit practice.
2. **`create_population/simulate_book_values.py`** (step 1) rescales the book
   values into three variants with a different share of total value held by
   items above the sampling interval (`SI = total / 100`):
   `BV_5pct_above_SI`, `BV_15pct_above_SI`, `BV_30pct_above_SI`. The total
   book value is kept fixed.
3. **`create_population/simulate_errors.py`** (step 2) injects
   overstatement errors into each variant for every combination of error
   frequency `f`, book-value/error correlation `corr` and total error rate
   `r` in `POPULATION_CONFIGS` (3 x 3 x 3 x 4 = 108 populations). No item's
   error may exceed its own book value. The frequency and total are hit
   exactly; the correlation is accepted within 0.05 of the target, with up to
   1000 fresh random draws. The `Summary` sheet reports the achieved values
   (`n_errors`, `achieved_error_total`, `achieved_corr`, `n_attempts`,
   `corr_within_tolerance`) for every population.
4. **`create_population/simulate_errors_extra_r.py`** (step 3) runs the same
   generator for the near-materiality error rates `r` = 1.8%, 1.95%, 2.05% and
   2.2% (108 populations), writing a separate workbook. It refuses to
   overwrite an existing file.
5. **`create_population/import_population.py`** (`import_population`) loads
   one `(BV_pop, f_target, corr_target, r_target)` population and returns a
   frame with columns `BV` (book value), `E` (error) and `ER` (taint,
   `E / BV`). A population is identified as
   `<BV_pop>_F<f>_C<corr>_R<r>`, e.g. `BV_5pct_above_SI_F0.2_C0.1_R0.01`.

## Analyses

### Main simulation (step 4)

`main.py` runs `simulation.run_sim.Simulation` with `SIMULATION_SETTINGS` on
the 108 populations of the main grid. For every sample size (30, 65, 100,
150, 200), confidence level (80%, 90%, 95%) and bound, it draws 10 000
samples and records the estimate and the upper error limit of each one.

| Bound | Design |
|---|---|
| `Poisson_Stringer`, `Binomial_Stringer`, `Moment_jfa_inventory` | Traditional MUS: systematic PPS over the whole population with `SI = Y / n`. An item hit more than once counts once; after selection, items with book value above `SI` are evaluated at face value and the rest are projected. |
| `HH` | Revised MUS: the certainty stratum is assigned before selection (items with `n * Y_i / Y >= 1`, recomputed on the remaining items until it stabilises); systematic PPS on the remaining items with `SI = Y_s / n_s`. |

Each population gets its own workbook, `results/results_<population>.xlsx`
(see [Output](#output)).

### Near-materiality simulation (step 5)

`main_extra_r.py` runs the same simulation, with the same settings and seeds,
on the 108 near-materiality populations, and writes to `results/extra_r/`.

### Combining results (step 6)

`testing/export_main.ipynb` has one section per grid: main, near-materiality
(`extra_r`) and task A1 (`no_certainty_stratum`). Each section concatenates
the `metrics` sheets of that grid's per-population workbooks, recovers
`BV_pop` / `f_target` / `corr_target` / `r_target` from the population ID,
adds relative metrics, and writes a combined workbook with a `metrics` sheet
and one `agg_<column>` sheet per grouping column:

- `results/main_simulation_results.xlsx` (main grid; also adds the taints of
  the certainty-stratum items);
- `results/extra_r/extra_simulation_results.xlsx`;
- `results/no_certainty_stratum/no_certainty_stratum_simulation_results.xlsx`.

### HH undercoverage diagnostics (step 7)

`run_diagnostics.py` rebuilds, from the replications already saved in steps 4
and 5, the diagnostics of `simulation/mus_diagnostics.py` for the `HH` bound,
without rerunning the simulation. For every population x sample size x
confidence level it passes each replication's estimate, its standard error
before the fallback rule, `se = (ULE_HH - EE_pred) / z`, and its number of
sampled errors `k` to the diagnostic accumulator. The output,
`results/diagnostics_by_cell.csv`, has one row per cell with a `source`
column (`main` or `extra_r`).

### Task A1: HH without the certainty stratum (steps 8 and 9)

Separates the effect of the sample size from the effect of the certainty
stratum. `main_no_stratum.py` runs the `HH` bound on the 108 populations of
the main grid (n = 100, 150, 200; 80%, 90%, 95%) with
`NO_STRATUM_SIMULATION_SETTINGS`:

- systematic PPS over the whole population with `SI = Y / n`, with no item
  removed;
- an item hit more than once enters once per hit, each hit projected as
  `SI * r_i` and counted in the standard deviation of the taints;
- estimate `(Y / n) * sum(r_j)`, standard error `Y * sd(r) / sqrt(n)` over the
  `n` selections (`ddof=1`, zero taints included), bound
  `estimate + z * SE`;
- fallback rule when no selection has an error: `Y * (1 - alpha^(1/n))`.

Each cell uses the same seeds as the matching `HH` cell of the main
simulation, so both designs use the same population order and the same
random draw for the start. The metrics sheet gets a `design` column
(`no_certainty_stratum`) and the number of distinct items per replication
(`Distinct items Mean/Min/Max`), since `real_n` here counts selections.
Results go to `results/no_certainty_stratum/`; the script refuses to run if
that folder already contains results.

`python run_diagnostics.py --no-stratum` (step 9) computes the same
diagnostics as step 7 on these results.

### Sample-size planning (step 10)

`run_sensitivity_analysis.py` evaluates how the analytical sample-size
formulas perform when the anticipated values used for planning differ from
the true ones. It runs on the populations below materiality (`r` = 0.2% and
1%, 54 populations) with `SAMPLE_PLANNING_SIMULATION_SETTINGS`. For each bound
and confidence level, the sample size is computed from the formula in
`simulation/sample_size_calculation.py`, using:

- the anticipated error as 0.70, 0.85, 1.00, 1.15 or 1.30 times the true
  error (all bounds);
- for `HH`, also the anticipated value-weighted standard deviation of the
  taints, `sigma_w = sqrt(sum (Y_i / Y) * (r_i - R)^2)` with `R = E / Y`
  (task A4), as 0.70, 0.85, 1.15 or 1.30 times the true one, and six
  combinations of both.

The planned sample size is rounded up and raised to at least 30. When the
formula cannot be used (it has no solution, or for `HH` the sample size
reaches the population size), the row is kept with `plannable = False` and
the reason in `obs`, and no simulation is run. Each planned sample size is
then simulated 10 000 times. The output is a single workbook,
`results/sensitivity_analysis_results.xlsx`, with a `metrics` sheet and one
`agg_<column>` sheet per grouping column.

### Task A2: HH planning with a minimum sample size (step 11)

Evaluates the planning procedure with the recommended minimum sample size
imposed: `n = max(minimum, formula n)`. `run_sensitivity_min_n.py` runs only
`HH` and only the anticipated-error sweep (0.70 to 1.30), on the same 54
populations, in two variants defined in `HH_MIN_N_PLANNING_VARIANTS`:

- minimum of 100 at 80%, 90% and 95%;
- minimum of 150 at 95%.

Every other cell of the planning grid is skipped, but each cell that runs
keeps the seed it had in step 10. Cells where the formula already gave at
least the minimum therefore reproduce the results of step 10. The output,
`results/sensitivity_analysis_results_HH_min_n.xlsx`, has the planning
`metrics` format plus an `n_min` column. The script refuses to overwrite an
existing output.

### Population and taint descriptions (step 12)

| Notebook | Purpose |
|---|---|
| `testing/population_info.ipynb` | Descriptive statistics of the book-value variants, certainty strata and error populations; exports `results/population_info.xlsx`, `results/error_population_info.csv` and `results/S3_populations_with_corr.csv` |
| `testing/taint_info.ipynb` | Taint distributions across the population grid; exports `results/taint_data.xlsx` |
| `testing/high_value_exploration.ipynb` | Exploration of the certainty-stratum assignment across sample sizes and `BV_pop` variants |
| `testing/test_data.ipynb` | Sanity check: loads a population and reruns the error generator |
| `testing/standard_deviation_comparison.ipynb` | Task A4: unweighted vs value-weighted sigma per population and the resulting `HH` sample sizes; exports `results/sample_size_comparison_sigma_weight.xlsx` |

### S3 Appendix (step 13)

`build_s3.py` assembles the six CSV files of S3 Appendix from the outputs of
the earlier steps. It does not recompute any simulation metric: it only adds
`grid` (`main` / `close_to_materiality`) and `side` (`below` / `above` the
materiality) columns, reshapes the per-confidence-level diagnostic columns
into one column each, and sorts the planning rows (whose order otherwise
depends on which worker finishes first). The population descriptions
(`S3_populations.csv`: realised error rate and correlation, items with taint 1,
unweighted and value-weighted sigma) are computed here from `clean_data/`.

| File | Source |
|---|---|
| `S3_main_simulation_cell_level.csv` | step 6, main grid |
| `S3_near_materiality_cell_level.csv` | step 6, near-materiality grid |
| `S3_no_exhaustive_stratum_cell_level.csv` | step 6, task A1 |
| `S3_diagnostic_cell_level.csv` | steps 7 and 9, plus `HH` decision metrics |
| `S3_planning_analysis_cell_level.csv` | steps 10 and 11, stacked |
| `S3_populations.csv` | steps 2 and 3 |

## Configuration

`config.py` defines:

- `RANDOM_SEED` (120): seed of the population generators (steps 1 to 3).
- `POPULATION_CONFIGS`: the grid of `BV_pop`, `f_target`, `corr_target` and
  `r_target`.
- `SIMULATION_SETTINGS`: main simulation (steps 4 and 5).
- `NO_STRATUM_SIMULATION_SETTINGS`: task A1 (step 8).
- `SAMPLE_PLANNING_SIMULATION_SETTINGS`: planning analysis (step 10).
- `HH_MIN_N_PLANNING_VARIANTS`: task A2 (step 11).

Shared fields:

| Field | Meaning |
|---|---|
| `sample_sizes` | Sample sizes (main simulations only; planning computes them) |
| `CL` | Confidence levels; every cell is run once per level, with `z = norm.ppf(CL)` |
| `iterations` | Monte Carlo replications per cell (10 000) |
| `seed` | Base seed of the simulations (120) |
| `TE_perc` | Materiality as a share of the total book value (0.02) |
| `configurations` | List of designs and bounds to run (fields below) |

Fields of each entry in `configurations`:

| Field | Accepted values | Meaning |
|---|---|---|
| `method` | `MUS` | Only MUS is implemented |
| `hv_selection` | `nothing`, `iterative`, `no_certainty_stratum` | No certainty stratum before selection (traditional MUS); certainty stratum assigned before selection (Revised MUS); no certainty stratum at any stage (task A1) |
| `selection_type` | `systematic_sampling`, `systematic_sampling_repeats`, `python` | Systematic PPS counting each item once; systematic PPS keeping repeated hits (task A1); weighted sampling without replacement (not used in the reported analyses) |
| `bound_estimator` | `HH`, `Mod_HH`, `Poisson_Stringer`, `Binomial_Stringer`, `Moment`, `Moment_jfa_inventory`, `Moment_jfa_accounts` | Bound (see [Estimators](#estimators)) |

Optional fields, used only by the revision analyses (when absent, the code
behaves as in the original runs):

| Field | Used in | Meaning |
|---|---|---|
| `seed_reference` | `NO_STRATUM_SIMULATION_SETTINGS` | Takes each cell's seed from its position in another grid (here the `HH` cells of `SIMULATION_SETTINGS`) |
| `min_sample_size_by_cl` | `HH_MIN_N_PLANNING_VARIANTS` | Minimum sample size per confidence level; 30 when absent |
| `run_filter` | `HH_MIN_N_PLANNING_VARIANTS` | Runs only the cells whose `bound_estimator`, `sweep` and `confidence_level` match; the skipped cells still advance the seed counter |

Planning-only fields: `anticipated_errors`, `anticipated_stds` and
`sample_size_combinations` (multipliers of the true error and of the true
standard deviation of the taints).

## Reproducibility

- All analyses use the base seed 120. The populations are generated from one
  random stream (`numpy.random.default_rng(120)`), so they depend on the order
  of the loops in `simulate_errors.py`.
- In the simulations, replication `i` of the cell in position `idx` of the
  loop (configurations x sample sizes x confidence levels, or the planning
  loop order) uses `random_state = 120 + idx * 10000 + i`. It seeds both the
  random permutation of the population order (`sklearn.utils.shuffle`, a new
  permutation in every replication) and the random start of the systematic
  selection (`numpy.random.default_rng`, uniform on `[0, SI)`). Each bound
  and confidence level therefore has its own replications.
- Cells that are skipped (planning cells that cannot be planned, or cells
  outside `run_filter`) still advance `idx`, so every other cell keeps its
  seed.
- With the settings above unchanged, the scripts reproduce the published
  runs. The revision analyses only use the optional fields listed in
  [Configuration](#configuration).
- `simulate_errors_extra_r.py`, `main_no_stratum.py` and
  `run_sensitivity_min_n.py` refuse to overwrite their outputs. `main.py`,
  `main_extra_r.py`, `run_sensitivity_analysis.py` and `run_diagnostics.py`
  overwrite theirs.

## Output

`Simulation.export()` (steps 4, 5 and 8) writes
`results_<population>.xlsx` with three sheets:

| Sheet | Contents |
|---|---|
| `results (€)` | One row per replication and cell |
| `descriptive statistics (€)` | Descriptive statistics per cell |
| `metrics` | One row per cell: bias, precision, coverage, acceptance and rejection rates, inconclusiveness, sample-size and skew metrics |

Columns of `results (€)`:

| Column | Meaning |
|---|---|
| `EE_pred` | Estimated population error (certainty stratum at face value plus projection) |
| `SE_pred` | Precision actually used in the bound (after the fallback rule, for `HH`) |
| `ULE_pred` | Upper error limit |
| `ULE_HH` | For `HH`, the bound from the main formula, before the fallback rule (`ULE_pred == ULE_HH` when the rule was not applied); empty for the other bounds |
| `real_n` | Items in the sample (traditional MUS: distinct items, so possibly fewer than `n`; task A1: selections, repeats included) |
| `number_errors` | Sampled items (task A1: selections) with an error outside the certainty items |
| `HV_error_freq`, `HV_error_amount` | Number and amount of errors among the certainty items |
| `distinct_items` | Task A1 only: distinct items among the selections |

For `HH`, the `metrics` sheet also splits coverage, acceptance and
inconclusiveness by whether the fallback rule was applied
(`Coverage (rule applied)`, `Coverage (rule NOT applied)`, ...) and reports
`Rate rule applied`.

The planning workbooks (steps 10 and 11) have one `metrics` row per planned
cell, with the planning keys (`sweep`, `anticipated_error_perc`,
`anticipated_std`, `sample_size`), `plannable`, `obs`, and (task A4)
`sigma_type` (`weighted`), `n_min` (minimum actually applied),
`formula_n_unweighted` and `n_unweighted_with_min` (the `HH` sample size the
earlier unweighted `std(E/BV)` would have given, before and after the minimum;
empty for the Stringer bounds).

## Estimators

All bounds share the same error projection (`Sample.estimate_error`): the
errors of the certainty items at face value, plus `SI * sum(E / BV)` over the
other sampled items. They differ in how they build the precision term.

| Estimator | Precision term | Sample-size formula | In the reported analyses |
|---|---|---|---|
| `HH` | `z * sd(E/BV) * Y_s / sqrt(n_s)`, `ddof=1`, zero taints included. Fallback rule when the sample outside the certainty stratum has no error: bound `= Ee + Y_s * (1 - alpha^(1/n_s))` | `n = (z * Y * sigma / (TE - AE))^2`; the planning analyses use the value-weighted `sigma_w` (task A4) | Yes |
| `Poisson_Stringer` | Basic precision `SI * RF` plus the incremental allowances of the ranked taints (Poisson factors) | Yes | Yes |
| `Binomial_Stringer` | Same construction with Beta (binomial) factors | Yes | Yes |
| `Moment_jfa_inventory` | Cornish-Fisher moment bound, following the `.moment()` method of the R package `jfa` (`m.type = "inventory"`) | No | Steps 4 and 5 only |
| `Moment`, `Moment_jfa_accounts` | Moment bound variants (different hypothetical tainting) | No | No |
| `Mod_HH` | `HH` with a finite-population correction | No | No |

The planning analyses (steps 10 and 11) need a sample-size formula, so they
only use `HH`, `Poisson_Stringer` and `Binomial_Stringer`. The `jfa` method is
reimplemented in Python; R is not needed. The docstrings in
`simulation/precision_estimation.py` give the exact formulas.

## How to cite

If you use this code, please cite it as described in
[`CITATION.cff`](CITATION.cff) (on GitHub, use "Cite this repository"):

Couto Dias, I., & S Coelho, P. Code accompanying MUS precision-bound
comparison study [Computer software].
https://github.com/IsabelCD/MUS_Article.
https://doi.org/10.5281/zenodo.23048247

The concept DOI above always resolves to the latest version. The simulated
populations are a separate dataset; see [Populations](#populations).
