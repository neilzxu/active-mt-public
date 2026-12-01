# R experiments

Run scripts from the working directories shown below so relative inputs and
shared utilities resolve correctly. A complete frozen R environment is not
available; each script declares the packages it uses.

## Correlated p-value experiments

From the repository's top folder:

```sh
cd R/corr_sims
Rscript corr_sims.R
```

Other examples in this folder cover power, scaling, and related constructions.
Common packages include dplyr, ggplot2, latex2exp, glue, and tidyverse.

## Papalexi screen analysis

```sh
cd R/papalexi
Rscript lpdens_2SLSpci2s.R
Rscript lpdens_2SLSpci2s_arbdep.R
Rscript computation_time.R
```

The included `pvals_papalexi.csv` provides the OLS and proximal p-values used by
these scripts. Dependencies include dplyr, ggplot2, latex2exp, lpdensity, and
viridis. Outputs go under `R/figures/`.

Alternatively, from the repository root, run `bash R/scripts/papalexi.sh` for
the density analysis and computation time plots.

`lpdens_sim.R` and `lpdens_sim_cor_and_scaling.R` contain the older synthetic
experiments. Read their settings and input requirements before running them.
The script `lpdens_sim.R` should be launched from `R/papalexi`.

## Log concavity experiments

See `log_concavity/README.md` for the original supporting simulation code and
its attribution. The active experiments are in `log_concavity/src/`.
`src/exp.R` uses the `here` package to find the repository root; the included
`.here` file marks it. These scripts use packages including here, MASS,
data.table, progress, tidyverse, ks, logcondens, glue, gtable, and cowplot.
Some legacy experiment and plot scripts expect locally generated inputs;
inspect their paths and settings before use.
