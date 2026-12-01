# Additional appendix simulations

This directory extends the manuscript's Gaussian and Beta simulation families.
It adds family level FDR, power, and query cost comparisons, independent pilot
choices of gamma, calibration sensitivity, and one simulated proximal example.
The executable design is in `run.py`; plotting is in `appendix_figures.py`.

## Reproduce

From the repository root, install `python/rebuttal_simulations/requirements.txt`
in a Python environment, then run:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python python/rebuttal_simulations/test_rules.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python python/rebuttal_simulations/run.py --replicates 2000 --workers 3
python python/rebuttal_simulations/appendix_figures.py --output output/appendix
```

The defaults use seed 20261024, 58 configurations, 2000 independent families per
configuration, and 5000 evaluation hypotheses (500 in the proximal example).
The testing level is 0.05. `--smoke --replicates 20 --output /tmp/active-mt-smoke`
runs one configuration per study. Use a fresh output directory when changing
code. Each checkpoint records its configuration, seed, repetitions, and source
SHA256; reuse requires all four to match. The manifests also record library
versions and platform. Raw output is ignored by Git. The `published/` directory
contains the numerical summaries, paired comparisons and manifests for the
figures included in the appendix.

## Models

### Gaussian proxy quality and tuning

Write H for alternative membership. The true statistic is Z=3.5H+epsilon_P and
the proxy is X=3.5aH+1.5epsilon_Q, where the standard normal errors have correlation
rho=0 or 0.5. Hypotheses have independent data across indices. Evaluation families
have fixed alternative fractions 0, 0.05 or 0.2. The quality parameter a is -1, 0
or 1: misleading, no marginal information about membership, or informative.
This keeps Figure 2's proxy sd 1.5, true sd 1, and zero null means. Signal is
increased for multiple testing; proxy signal and correlation are varied separately.

Use P=Phi(-Z), Q=Phi(-X), E=exp(lambda*Z-lambda^2/2), and
F=exp(lambda*X-lambda^2/2). Set lambda=2 before seeing any data. E has null expectation one; F need not be an e-value.
Gamma is 0.1, 0.5 or 0.9. Compare active BH, active BY, active e-BH, full querying,
and independent random querying. BY and e-BH are also compared at the same
population expected query rate, with the latter's gamma obtained analytically
from the simulation distribution. Infeasible matches are omitted. Their power
ordering is specific to these p/e constructions. Fixed gamma and independent data
across hypotheses make ordinary BH applicable to the basic active p-values here.
This does not assert preservation of independence for arbitrary proxy mechanisms.

For tuning, independent pilots of 200 or 1000 paired observations maximize the
paper's empirical log growth objective over a fixed gamma grid. Pilot membership
is i.i.d. Bernoulli with the stated alternative fraction. A 200000-draw independent
reference approximates the population growth choice, which is not a power oracle.
Budget tuning instead uses a leave one out choice gamma_i from all F_j with
j different from i. Candidate target query fractions are 0.2, 0.3, 0.4, 0.5,
0.6, 0.75, 0.9 and 0.97; retain targets at least 0.025 above the population
minimum query rate at gamma=1. Population information selects only the simulation
grid, not gamma_i. It uses no
separate pilot or extra true queries. Each gamma_i is independent of the current
pair under independence across hypotheses; e-BH allows the resulting dependence
across active e-values. Sorted suffix sums and bisection solve the budget equation.
An infeasible case returns gamma_i=1 and is recorded. A fixed random comparator
rate is estimated on 200 independent reference families used only by the simulator,
not by the active method. Its reference SE is saved separately. True paired pilot
queries count in the total cost. A random comparator spends those queries on
evaluation instead; it is capped at full evaluation if total spending exceeds K.

### Beta density and conditional law

The density study uses the original Setting B marginals: null Q~Beta(0.5,1),
null P uniform, and alternative Q,P~Beta(0.2,1). A Gaussian copula with rho=0 or
0.5 couples each pair. This differs from the old Iman-Conover implementation:
it generates independent pairs and preserves the population Beta marginals;
rho is a latent Gaussian correlation, not a rank correlation.

Disjoint calibration samples contain 250 or 1000 proxies. Alternative contamination
is 0, 0.1 or 0.2 with independent Bernoulli membership. Compare the known density
and its exact lower bound 0.5, a Beta(a,1) maximum likelihood fit, and a fixed
20-bin histogram with 0.5 pseudocount per bin. Eta is 0.5 or 1. The fitted methods
are transparent sensitivity examples, not reruns of the original local polynomial
estimator. The histogram has approximation bias near zero even with unlimited
calibration data. Proxy-only calibration does not query true statistics, assuming
presumed-null labels are supplied externally; acquiring labels is not priced.

The conditional law study uses the same Beta marginals and copula with rho=0.5.
Calibration pairs are transformed to normal scores using Phi^-1(sqrt(Q)) and
Phi^-1(P); a normal linear regression fits the null conditional law. Evaluation
proxies use the calibration null transformation. Compare the fitted law, the exact
evaluation null conditional law, a deliberately wrong independence law, and direct
random queries. Calibration contamination is 0, 0.1 or 0.2. An additional
misspecification case changes the evaluation null Q shape from 0.5 to 0.2,
another shape already used in the original settings. This intentionally violates
stability of the calibration law. The exact law accounts for the change.

Total true query budgets are 0.25K, 0.5K, 0.75K, or calibration size alone.
Infeasible budgets are omitted. Calibration pairs are outside the evaluation
family and charged before independent evaluation queries. The known law is charged
the same calibration count to isolate estimation error; knowing the law in practice
would not require fitting. No reuse across future families is assumed. The wrong
independence reconstruction is marginally uniform in this model, despite having
an incorrect conditional law; misspecification need not always inflate error.

### Statistics computed from the same cells

Use 500 independent hypotheses with 1000 cells each, alternative fraction 0 or
0.2, and effect 0.2. With independent standard normal U and noise terms, set
A~Bernoulli(expit(cU)), Z=U+0.5epsilon_Z, W=U+0.5epsilon_W, and
Y=0.2HA+bU+epsilon_Y. Confounding c is 0, 0.75 or 1.5. Half the nulls have b=1.5;
other nulls and alternatives have b=0.2. Both controls satisfy the linear bridge
and the stated exclusion restrictions. OLS and proximal statistics use the same
cells. This is a small model example, not biological validation of the screen.

The proximal estimate is exactly identified IV with instruments [1,A,Z] and
regressors [1,A,W]. HC1 sandwich errors include first stage uncertainty. Numerical
checks compare the coefficient with two stage regression and the covariance
with the full stacked estimating equation sandwich, including cross derivatives.
Proximal p-values are asymptotic; their marginal null rejection rate is recorded.
The paper now displays only marginal null rejection at threshold 0.05 for the
proximal p-value, basic active p-value with gamma=0.9, and density active p-value
fitted on 200 separate null proxies. No BH or BY procedure is applied to the
displayed comparison. The existing raw simulation files retain earlier power,
query and FDR measurements for provenance; those measurements are not displayed
in the proximal figure or discussed as proximal multiple testing results.
A rejection rate near 0.05 at one threshold does not establish superuniformity
throughout the null CDF.

## Measurements and checks

FDR is the mean V/max(R,1); power is the mean fraction of alternatives rejected.
Global null power is undefined. Every method retains all K hypotheses in its
multiple testing denominator. Unqueried random baseline p-values are one and
e-values are zero. All procedures use the same family and query uniforms within
a replicate so comparisons are paired. Random queries are independent of data.
Expected budgets are matched, rather than forcing an equal realized query count.

Figures use mean plus/minus 1.96 Monte Carlo standard errors across families.
Paired difference standard errors are saved separately. A common fitted null law
can induce dependence among evaluation p-values even when the raw pairs are
independent. Plug-in FDR curves are empirical and carry no general FDR theorem.

Seventeen checks cover testing thresholds, branch behavior, null validity,
analytical budgets, density normalization, the revised Gaussian variance,
the Beta conditional-law oracle, proximal covariance, and the leave one out
solution against explicit exclusion, including invariance to the current proxy, and feasibility of the budget grid.

Query counts measure logical method costs. All true statistics are generated
internally to evaluate counterfactual methods, so program runtime is not evidence
of a computational speedup. Optional boosting, biological control checks, a
general allocation efficiency theorem, and a learned conditional-law validity
theorem are outside these simulations.

The other local analysis scripts and old result directories predate this appendix
design and are not inputs to the published figures.

The tuning figure shows leave one out budget curves and full querying. A small
LaTeX table, `pilot_tuning_table.tex`, reports the paired pilot comparisons; its
parenthesized values are one Monte Carlo standard error. Both are exported by
`appendix_figures.py --figures tuning`.
