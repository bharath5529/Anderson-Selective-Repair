# Selective repair of Anderson proposals for coupled nonlinear integral equations

The main claim concerns the cost of checking selectively replaced states under trusted operator evaluation. The comparison with Newton–Krylov is inconclusive on the biased 1,024-node Gaussian cases. The three-step adaptive pause can fail on periodic errors near q = 0.999. Read the failed cases together with the timing results.

## Start on Windows with Anaconda

Extract the ZIP, open Anaconda Prompt in this directory and run

    conda create -n bhoomi_v2 python=3.12 -y
    conda activate bhoomi_v2
    python -m pip install -r requirements.txt
    python validate.py

For interactive inspection, install JupyterLab in this environment and open Results.ipynb. The stored results are immediately usable. A full recomputation is optional.

    python reproduce.py

This creates a fresh sibling directory, then runs all sweeps, timing, comparisons, continuation tests, summaries and figures. It requires a writable parent directory. No network is required after installation. The implementation uses CPU arrays and up to six worker processes. Timed solves run in one process. Scripts called individually write their own CSV or plot files in the current folder. Avoid running those directly in an archival copy. The notebook and validate.py only read the archive. Python 3.12.16 was used on Linux. Floating-point decisions near thresholds can differ on another BLAS build. Timing values will vary. The archived count validation is deliberately specific to the recorded run. If a regenerated run changes the cap counts, use checkfiles.py and inspect differences.

## Outputs

|File|Rows|Design|
|---|---:|---|
|core.csv|8100|Ten families, seeds 0–29, four states, 64 nodes, clean and three proposal perturbations|
|lean.csv|1200|Retrospective fixed-depth nested repair on the same cases|
|apps.csv|660|64-angle H-equation and 34-node opinion model|
|grid.csv|70|Ten grid sequences at seed 71|
|sweep.csv|288|Depth, gain, precision and error at seed 60|
|noise.csv|480|Rational kernel, eight standard deviations, seeds 100–129|
|ablations.csv|2700|Ten variants on 270 conditions with seeds 30–59|
|timing.csv|600|Eight states, heterogeneous, 128 nodes, seeds 300–329|
|scaling.csv|88|Gaussian, seed 222, separate node and state sweeps|
|fresh.csv|1920|Four families, eight states, seeds 400–429, includes binary16 proposal rounding|
|confirm.csv|300|Four states, Gaussian, 1024 nodes, seeds 500–529|

Each record is one configuration and method. The tables are not independent samples. Only timing, scaling and confirm use median-of-three timings. Input generation, the dense comparison inverse and kernel allocation are excluded. Peak memory is a separate tracemalloc solve and excludes the input model. Statistics use the paired seed, not repeated measurements.

## Audits

- bounds.csv compares 2,400 terminal states against separate tighter Newton solves.
- audit.csv aggregates 16 direct comparisons per initial condition and counts radius exclusions.
- precision.csv compares every float32 sweep solve with a float64 reference.
- recovery.csv records Newton continuations of capped runs. These do not replace any original record.
- stats.csv and confirm_stats.csv contain paired contrasts, percentile bootstrap intervals, Wilcoxon and Holm results. stats.csv includes Friedman statistics and signed rank-biserial effects. The two test families were adjusted separately.
- figures contains the nine manuscript illustrations in PNG and vector PDF. diagnostics contains six optional plots. refs.txt maps manuscript bibliography numbers to lines.

## Columns and method codes

The columns f, seed, mode, method define the family, random stream, fault regime and solver. Other designs add m, n, q, depth, prec or amp. Model defaults are recorded in model.py and job generators. Steps are outer updates. Rows counts nonlinear block rows including the initial evaluation. Batches equals rows divided by m. Checks counts coupled evaluations including Jacobian-vector products. Use checks for the H and Network models because their work occurs at recombination. ms is elapsed solve time in milliseconds. kib measures peak traced KiB. accept counts accepted initial accelerated trials, reject counts initial failed trial checks, mixed counts accepted partial replacement prefixes or masks, pre counts excluded coordinates and held counts temporarily suppressed states. bad counts nested fallbacks exceeding the expected score decrease by over 1e-11. ok records attainment of tolerance. score is the weighted comparison bound in exact arithmetic. err, rmse and rel refer to grid maximum error, root mean square error and relative Euclidean error. res is maximum absolute residual. The application references are discrete; in other cases the reference function is manufactured.

ACSA uses adaptive history, row holds and a pause. Lean uses a fixed history without holds or pauses. Whole, Reset and Pause reject the complete trial and differ in history reset and suspension. Six means endpoints plus single replacements, so its candidate count is m+2. Full enumerates all binary masks for four states. Filter, Restart, Ridge and Damped are controlled strategy implementations. They are not reproductions of full third-party algorithms. See the manuscript for ablation names. Exp and Abel label the exponential and transformed endpoint-singular tests. H denotes radiative transfer.

## Data provenance and limits

The bundled karate.txt contains 78 unweighted undirected edges using zero-based node labels. It was derived by taking the union of nonzero entries in the NetworkX Zachary adjacency data at https://networkx.org/documentation/stable/_modules/networkx/generators/social.html (Zachary 1977, doi:10.1086/jar.33.4.3629752). Opinions are simulated. Radiative transfer is a mathematical application, not measured experimental data. Other cases are generated. Perturbations affect only proposals. No reliability claim is made about corrupted residual evaluators.

## Manuscript crosswalk

Tables 1–2 specify designs. Table 3 combines core and lean. Table 4 uses grid. Tables 5–6 use timing and stats. Table 7 uses confirm. Table 8 uses ablations. Table 9 uses apps. The fixed-depth comparator was introduced after earlier exploration. Results are exploratory without preregistration. This folder is intended for a reproducibility repository. No public upload or license decision is implied.
