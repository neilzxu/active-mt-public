# Published appendix results

These summaries are the inputs to the pilot table and six figures in Supplement S.3.3.
The 58 configurations each contain 2000 independent families (116000 total).
`summary.csv` reports every method, including the global null and 5% alternative
checks not all shown in the figures. `paired_comparisons.csv` records active
minus matched random differences and their Monte Carlo standard errors.

The original manifest records the 52 unchanged configurations and the superseded
pilot budget tuning runs. `manifest_tuning_loo.json` replaces those six tuning
configurations with leave one out budget sweeps and retained paired pilot comparisons. Both give the seed, library
versions and source hash; `validation.json` distinguishes the two source versions. `validation.json` records the completed numerical checks and file hashes.
`tuning_diagnostics.csv` records leave one out feasibility, gamma ranges, and
the independent random baseline reference uncertainty.
Raw replicate files remain in the ignored results directory and can be recreated
with the documented commands. To redraw the committed numerical summaries:

```sh
python python/rebuttal_simulations/appendix_figures.py --results python/rebuttal_simulations/published --output output/appendix
```

The main README specifies distributions, cost accounting and the distinction
between marginal validity checks and empirical family level FDR comparisons.

To rerun and replace only the updated tuning results, preserving the other studies:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python python/rebuttal_simulations/run.py --studies tuning --replicates 2000 --workers 3 --output python/rebuttal_simulations/results/tuning_budget_curves
python python/rebuttal_simulations/publish_tuning.py
python python/rebuttal_simulations/appendix_figures.py --results python/rebuttal_simulations/published --figures tuning --output output/appendix
```
