# Active multiple testing with proxy p-values and e-values

Code accompanying the paper by Ziyu Xu, Catherine Wang, Larry Wasserman,
Kathryn Roeder, and Aaditya Ramdas.

This public repository is a cleaned snapshot of the research code, published
with one initial commit. It includes the original R and Python experiments,
the additional appendix simulations, and the saved numerical summaries used
for the appendix figures. It does not include the private development history.

## Start here

The additional appendix simulations have the most complete reproduction workflow.
Python 3.14 was used for the saved runs; exact package versions are recorded in
`python/rebuttal_simulations/requirements.txt` and the published manifests.
From this repository's top folder:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r python/rebuttal_simulations/requirements.txt
make test
make appendix-figures
```

`make appendix-figures` redraws six figures and a pilot tuning table using the
included numerical summaries. Outputs go to `output/appendix`.
It does not rerun the full simulation suite.

For a short run covering one configuration per study:

```sh
make smoke
```

To run all 58 configurations with 2000 families each:

```sh
make simulations
```

Full runs can take substantial time. Use a fresh results directory when changing
simulation code. The runner records seeds, parameters, library versions, and source
hashes, and rejects incompatible checkpoints. See
[`python/rebuttal_simulations/README.md`](python/rebuttal_simulations/README.md)
for the model definitions, cost accounting, and interpretation of the results.
The proximal example reports marginal null rejection at threshold 0.05.

## Repository contents

| Folder | Contents |
| --- | --- |
| `python/rebuttal_simulations/` | Additional appendix simulations, checks, and figure exporter |
| `python/rebuttal_simulations/published/` | Saved summaries, paired comparisons, tuning diagnostics, and run manifests |
| `python/active_mt/` | Original active testing and e-BH implementations |
| `python/scripts/` | Original Gaussian experiments and plotting scripts |
| `R/corr_sims/` | Original correlated p-value examples and simulations |
| `R/papalexi/` | Papalexi screen analysis and included p-value input table |
| `R/utils/` | Shared R testing utilities |
| `R/log_concavity/` | Log concavity experiments and supporting code, including attributed source from other authors |

## Original analyses

The original Python code uses the separate environment recorded in
`python/pyproject.toml` and `python/poetry.lock`. It predates the appendix
simulation environment. See [`python/README.md`](python/README.md) for setup.

For the R experiments, see [`R/README.md`](R/README.md). Run scripts that source
`../utils/` from their own folder. For example:

```sh
cd R/papalexi
Rscript lpdens_2SLSpci2s.R
```

The included `R/papalexi/pvals_papalexi.csv` is the input to the screen analysis.
Raw biological count data and the upstream preprocessing pipeline are not in
this repository. The screen data import project is
<https://github.com/Katsevich-Lab/import-papalexi-2021>.

Legacy scripts and saved datasets are retained for provenance. Some expect
locally generated inputs or older package versions. A complete frozen R
environment and an exact rerun manifest for every older figure are unavailable.
The appendix workflow above is distinct from those older experiments.

## What is excluded

Generated figure PDFs, the large original Python result dump, ignored raw
appendix replicates, virtual environments, internal review notes, and system
files are excluded. Compact published appendix results and the original
log concavity CSV datasets are retained. The source provenance and the cleanup
scope are recorded in `SOURCE_SNAPSHOT.json`.

## Attribution and reuse

See [`NOTICE.md`](NOTICE.md) and `R/log_concavity/README.md` for attribution.
No new license is assigned by this snapshot. Public availability does not
change the rights or terms of code supplied by other authors.
