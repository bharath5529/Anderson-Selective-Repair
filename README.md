# Selective componentwise repair for Anderson acceleration in coupled nonlinear integral equations with convergence guarantees and adaptive recovery

This repository provides Python solvers, benchmarks, run-level results and scripts for reproducing the paper's figures and statistical comparisons. The method retains usable components of an Anderson proposal, checks the coupled residual and can switch to safeguarded Newton–Krylov recovery when progress slows. The convergence bound assumes a matrix contraction and reliable residual evaluation in exact arithmetic.

## Getting started

All benchmark inputs are included or generated locally. No GPU is required. Open [the follow-up notebook](Results_V3.ipynb) or [the initial study](V2/Results.ipynb) to explore the archived results. Keep the project structure intact.

| Task | Command from the repository root |
|---|---|
| Install dependencies with Python 3.12 | `python -m pip install -r requirements.txt` |
| Verify the archive and run numerical checks | `python run_all.py` |
| Recompute the initial study and follow-up | `python run_all.py --rebuild` |
| Recompute the additional validation experiments | `python validation/rebuild.py` |

Use both rebuild commands to repeat all experimental stages. See [validation details](validation/README.md) for the second processor, recovery sensitivity and large-grid checks.

## Windows with Anaconda

    conda create -n bhoomi3 python=3.12 -y
    conda activate bhoomi3
    python -m pip install -r requirements.txt
    python run_all.py

For optional interactive inspection install JupyterLab in the same environment. The notebook is a convenience and is not required by the command-line pipeline.

## Experimental setup

The initial core sweep uses four states and 64 nodes per state. The follow-up primary sweep uses four states and 96 nodes, ten problem families and five arithmetic conditions. Each of 30 seeded cases is evaluated with seven methods. The serial follow-up uses four states, 1,024 nodes, Gaussian coupling with q = 0.83, and a randomized method order within each repetition. Three measurements yield one median per seed, method and condition. Use the 30 paired seeds for inference. See V2/README.md for the initial sweeps and the table below for the follow-up.

## Verify or rebuild both stages

The default command checks SHA-256 digests, archived counts and numerical properties. Use an unmodified checkout with Python assertions enabled. To repeat all sweeps and analyses after verification, run

    python run_all.py --rebuild

The initial study writes to rebuild_* inside this repository. The follow-up writes to SelectiveRepair_* alongside the repository. Both print their output paths. Replay always uses the archived initial failure index for comparability. The directories contain new measurements. Compare convergence, errors and work before interpreting timing differences.

## Reproduce only the follow-up

    python reproduce.py

This runs the entire follow-up in a new sibling directory without overwriting the archive. It prints the output location. Allow several minutes or more, a writable parent directory and several GB of memory for dense problems. The baseline study in V2 has its own reproduce.py, README and Results.ipynb. For a full rebuild of that earlier study run python V2/reproduce.py separately. The V3 replay reads the archived V2/recovery.csv as a fixed index of earlier failures and starts again at the original initial guesses. To study your own failure list, copy the project and edit that index in the copy.

Run the orchestration script if preserving results matters. Running the individual experiment scripts directly replaces their respective output files in the current directory. Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3 and matplotlib 3.10.8. We ran on Linux x86-64, Intel Xeon Platinum 8573C, with single-threaded BLAS settings. Times are machine dependent. The Python drivers for parameter sweeps start five or six CPU workers, whereas the large-grid and paired timing drivers run serially.

## Interpretation

Switch starts adaptive componentwise safeguarded Anderson acceleration, changes to fixed-depth repair after an exclusion or initial rejection, and invokes safeguarded Newton–Krylov if the score fails to decrease tenfold over eight updates. The stops refer to a discrete error bound in exact arithmetic. They do not certify continuous discretization error or floating-point roundoff. No algorithm sees the selected coordinate as a decision input. The simulation chooses a state by the seed modulo dimension. target logs whether the exclusion mask included it.

The strongest conditional advantage over whole-vector rejection occurred in One16. In the matched comparison Newton recovery accounts for much of the success rate and LeanN remains competitive. Rounded storage can limit reachable accuracy, especially for an unguarded method. These comparisons measure solver behavior under a precision policy, not GPU throughput or hardware fault rates. The V2 active-bias cases and follow-up rounding experiments are separate.

## Data map

| Script | Output | Scope |
|---|---|---|
| study.py | primary.csv | 10,500 outcomes from ten families, 30 seeds (600–629), five modes and seven methods |
| study.py | removal.csv | 1,080 outcomes, three families, 30 seeds, three regimes and four repair variants |
| study.py large | large.csv | 162 single timings at 1,024, 2,048 and 4,096 nodes over three families and seeds 720–722 |
| benchmarks.py | green.csv | 1,680 Bratu and MGH tests, seeds 780–809, four modes and seven methods |
| benchmarks.py | green_grid.csv | 15 reference calculations for the lower Bratu branch, outside solver totals |
| followup.py | matched.csv | 4,500 matched controls with seeds 850–879 |
| followup.py | tolerance.csv | 1,080 sensitivity outcomes with seeds 880–909 |
| timing_v3.py | serial.csv | 450 median-of-three timings, 1,024 nodes, seeds 1000–1029 |
| replay.py | replay.csv | 836 from 209 distinct capped settings and four methods |
| analysis_v3.py | paired.csv | 24 signed-rank comparisons, seed bootstrap intervals, rank-biserial effects and Holm adjustment |
| figures_v3.py | figures | Figures 10–13 as PNGs and vector PDFs |

V3 has 20,288 solver records including replay, not 20,288 independent problems. With 16,406 in V2 the combined number is 36,694. The V2 and V3 times were obtained in separate runs. Compare methods only within each experiment. Parallel timing columns are diagnostic. V2/figures contains Figures 1–9 and V2/diagnostics has extra plots. The top-level references.txt lists the manuscript sources in citation order.

## Implementation guide

- solver.py contains the model, trusted residual and proposal algorithms. AAoptD follows Chen and Vuik, doi:10.1016/j.cam.2024.116077, Algorithm 3. AAP uses Feng, Laiu and Strohmer, doi:10.1137/24M1676922, with three Picard steps and unit mixing. checks.py independently checks the initial accelerated proposals against affine-coefficient solutions.
- benchmarks.py implements the Bratu Green form (doi:10.1016/j.cam.2013.03.024) and the discrete integral equation in Moré, Garbow and Hillstrom (doi:10.1145/355934.355936). The clipped boxes and starts are experimental choices. The observed karate-club connections are documented in V2/README.md.
- validate_v3.py audits row counts, compares solutions with independently computed roots and tests the coordinate exclusion rule. results_review.py and summarize.py print descriptive summaries. The precision in fp32ls is applied to the history matrices and right-hand side. one32 and one16 round a single extrapolated state. all32 rounds every extrapolated state. Newton and pure Picard do not form those extrapolations. periodic and two are additive offsets used only in marked controls and replay.
- WholeN and LeanN share the progress test with Switch. NoDetect disables screening, NoLean suppresses the transition to Lean, and NoNewton disables recovery. lean_at and newton_at are one-based transition steps with zero for no transition. events counts proposals with a screen exclusion. pre counts excluded coordinates. rows counts the number of block rows evaluated, batches is rows divided by the number of states and checks includes all coupled map evaluations. For Bratu and MGH the dense product is in the combination stage, so use checks. Additional solver fields follow V2/README.md.
- The default cap is 300 updates with target 1e-8 except for large.csv (cap 100) and tolerance.csv (target given per row). For Green models n is the number of internal nodes. The Boolean ok is one if tolerance was met. Records with ok zero remain included. The Python solver returns the solution along with its metrics.

## Verification

The saved runs were produced with the included computational routines. The checks can be run without recomputing all performance measurements. The script reproduce.py launches the same entry points in sequence. A new platform may vary in timing and in borderline numerical decisions.

## Final exploratory comparison

Run python posthoc.py after analysis_v3.py to reproduce Section 8.1. The new script adds six exploratory paired contrasts using the saved 30 serial seeds. Positive differences mean time or work saved relative to the baseline. The field original_holm24 is blank for added tests. The field holm30 adjusts all 30 p-values together. Timing intervals use 10,000 paired bootstrap resamples and are marginal. These are new analyses of existing records, not independent experiments. The original 24 tests remain available in paired.csv.

## Second-processor validation

The validation folder covers manuscript Sections 7.7–7.10. See [the validation guide](validation/README.md). After installation run `python validation/rebuild.py` for these additional experiments. This is separate from the original two-stage rebuild. The 16,384-node test uses structured matrix products and checks the final residual in dense blocks. The main paired results are in validation/fresh.csv and validation/contrasts.csv.
