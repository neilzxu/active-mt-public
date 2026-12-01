# Python code

## Additional appendix experiments

Use the setup and Make targets in the top level README. The exact environment
for those experiments is in `rebuttal_simulations/requirements.txt`; this is
separate from the original Poetry environment below.

## Original experiments

`active_mt/` implements active testing and e-BH. `scripts/exp.py` runs the
original Gaussian experiments and calls `scripts/visualize.py` to draw plots.
The original environment is recorded in `pyproject.toml` and `poetry.lock`.
Use a Python version supported by that lockfile; it predates Python 3.14.

From this folder, with Poetry installed:

```sh
poetry install
poetry run pip install pandas matplotlib seaborn tables
poetry run python scripts/exp.py
```

The plotting dependencies were not declared in the original Poetry file and
are installed separately above. The example writes figures under
`python/figures/gaussian_rho/`. Its experiment settings are in the script.
No large original Python result dump or generated figure PDFs are distributed.
