from typing import Optional, List, Any, Tuple, Union

import os
from itertools import product
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import multivariate_normal
import pandas as pd
from tqdm import tqdm

from active_mt.ebh import apply_ebh, ActiveE, SampleTopB, RandB
from visualize import plot_true_discoveries

def dag_gaussian_data(
    K: float,
    alt_prop: float,
    proxy_var: float,
    bias: float = 0,
    mu_type: Union[str, float] = "halfnorm",
    rng: Optional[np.random.Generator] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Generate Gaussian data with specified parameters.

    @param K: Number of hypotheses.
    @param rho: Correlation coefficient.
    @param alt_prop: Proportion of alternative hypotheses.
    @param bias: bias of proxy null mean
    @param
    @param rng: Random number generator.
    @return: Tuple of alternative vector and noise data.
    """
    alt_ct = int(np.ceil(K * alt_prop))
    alt_vec = np.zeros(K)
    alt_vec[:alt_ct] = 1

    mus = np.zeros(K)
    if isinstance(mu_type, float):
        mus[:alt_ct] = mu_type
    else:  # draw from half normal assert mu_type == "halfnorm"
        mus[:alt_ct] = np.abs(rng.normal(0, np.sqrt(2 * np.log(K)), mus[:alt_ct].shape))

    res = np.zeros(shape=(K, 2))
    if proxy_var == 0:
        proxy_noise = np.zeros(mus.shape)
    else:
        proxy_noise = rng.normal(0, proxy_var, mus.shape)
    true_noise = rng.normal(0, 1, mus.shape)

    res[:, 0] += mus + true_noise + proxy_noise
    res[:, 1] += mus + true_noise
    return alt_vec, res




def basic_gaussian_data(
    K: float,
    rho: float,
    alt_prop: float,
    bias: float,
    mu_type: Union[str, float] = "halfnorm",
    alt_var: float=10,
    rng: Optional[np.random.Generator] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Generate Gaussian data with specified parameters.

    @param K: Number of hypotheses.
    @param rho: Correlation coefficient.
    @param alt_prop: Proportion of alternative hypotheses.
    @param rng: Random number generator.
    @return: Tuple of alternative vector and noise data.
    """
    alt_ct = int(np.ceil(K * alt_prop))
    alt_vec = np.zeros(K)
    alt_vec[:alt_ct] = 1

    mus = np.zeros(K)
    proxy_mus = np.zeros(mus.shape)
    if isinstance(mu_type, float):
        alt_mu = mu_type
    else:  # draw from half normal assert mu_type == "halfnorm"
        mus[:alt_ct] = np.abs(rng.normal(0, np.sqrt(2 * np.log(K)), mus[:alt_ct].shape))

    proxy_mus[:alt_ct] = mus[:alt_ct]
    proxy_mus += (1 - rho) * bias  # constant bias shift

    res = np.zeros(shape=(K, 2))

    alt_cov = np.diag(np.array([1, alt_var]))
    null_cov = np.diag(np.ones(2))
    for cov, ct, indices in [(alt_cov, alt_ct, np.arange(alt_ct)), (null_cov, K - alt_ct, np.arange(alt_ct, K))]:
        cov[0, 1] = cov[1, 0] = rho
        noise = multivariate_normal.rvs(mean=None, cov=cov, size=ct, random_state=rng)
        res[indices, :] = noise
    res[:, 0] += proxy_mus
    res[:, 1] += mus
    return alt_vec, res


def gaussian_data(
    K: float,
    rho: float,
    alt_prop: float,
    mu_type: Union[str, float] = "halfnorm",
    rng: Optional[np.random.Generator] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Generate Gaussian data with specified parameters.

    @param K: Number of hypotheses.
    @param rho: Correlation coefficient.
    @param alt_prop: Proportion of alternative hypotheses.
    @param rng: Random number generator.
    @return: Tuple of alternative vector and noise data.
    """
    alt_ct = int(np.ceil(K * alt_prop))
    alt_vec = np.zeros(K)
    alt_vec[:alt_ct] = 1

    mus = np.zeros(K)
    proxy_mus = np.zeros(mus.shape)
    if isinstance(mu_type, float):
        alt_mu = mu_type
        mus[:alt_ct] = alt_mu
        proxy_mus[alt_ct:] = (1 - rho) * alt_mu
    else:  # draw from half normal
        assert mu_type == "halfnorm"
        mus[:alt_ct] = np.abs(rng.normal(0, np.sqrt(2 * np.log(K)), mus[:alt_ct].shape))
        proxy_mus[alt_ct:] = (1 - rho) * np.abs(
            rng.normal(0, np.sqrt(2 * np.log(K)), proxy_mus[alt_ct:].shape)
        )

    proxy_mus[:alt_ct] = rho * mus[:alt_ct]

    cov = np.diag(np.ones(2))
    cov[0, 1] = cov[1, 0] = rho
    noise = multivariate_normal.rvs(mean=np.zeros(2), cov=cov, size=K, random_state=rng)
    noise[:, 0] += proxy_mus
    noise[:, 1] += mus
    return alt_vec, noise


def gaussian_e_value(xs: np.ndarray, lam: float) -> np.ndarray:
    """
    Calculate Gaussian e-values.

    @param xs: Array of data points.
    @param lam: Lambda parameter for e-value calculation.
    @return: Array of e-values.
    """
    e_values = np.exp((lam * xs) - ((lam**2) / 2))
    return e_values


def run_trial(
    K: int,
    alpha: float,
    rho: float,
    c: float,
    B: Optional[float],
    seed: float,
    pi: float = 0.2,
    prop_neg: float = 0.0,
) -> List[dict]:
    """
    Run a single trial of the experiment.

    @param K: Number of hypotheses.
    @param alpha: Significance level.
    @param rho: Correlation coefficient.
    @param c: Aggressiveness parameter for ActiveE.
    @param B: Optional budget parameter.
    @param seed: Random seed.
    @param pi: Proportion of alternative hypotheses.
    @param prop_neg: Proportion of negative correlation.
    @return: List of results for different methods.
    """
    rng = np.random.default_rng(seed)

    # Create Gaussian data
    neg_ct = int(np.floor(prop_neg * K))
    pos_ct = K - neg_ct
    # alts, data = basic_gaussian_data(pos_ct, rho, alt_prop=pi, bias=0.5, mu_type='halfnorm', rng=rng)
    proxy_var = max((1 / rho) - 1, 0)
    alts, data = dag_gaussian_data(pos_ct, alt_prop=pi, proxy_var=proxy_var, bias=0.5 * (1 - rho), mu_type='halfnorm', rng=rng)
    if neg_ct > 0:
        neg_alts, neg_data = gaussian_data(neg_ct, -1 * rho, alt_prop=pi, rng=rng)
        alts = np.concatenate([alts, neg_alts])
        data = np.concatenate([data, neg_data])

    standard_args = {
        "K": K,
        "alpha": alpha,
        "c": c,
        "rho": rho,
        "pi": pi,
        "seed": seed,
        "alt": alts,
    }

    # Create proxy and true e-values
    lam = np.sqrt(np.log(K / alpha))
    corr_values = gaussian_e_value(xs=data, lam=lam)
    f_vals, e_vals = corr_values[:, 0], corr_values[:, 1]

    clses = [lambda i=i: e_vals[i] for i in range(K)]

    if B is None:
        ae = ActiveE(f_vals=f_vals, e_val_closures=clses, c=c, sampling="simple")
    else:
        ae = ActiveE(f_vals=f_vals, e_val_closures=clses, c=c, B=B)
    act_mask_T, act_e_vals = ae.sample_e_value(rng)
    ext_rand = ae._p.copy()
    ext_rand[~act_mask_T] = 1.0
    _, act_rejvec = apply_ebh(act_e_vals, alpha, ext_rand=ext_rand)

    sua = SampleTopB(alpha=alpha, f_vals=f_vals, e_val_closures=clses, B=B)
    sua_mask_T, sua_e_vals = sua.sample_e_value(rng)
    _, sua_rejvec = apply_ebh(sua_e_vals, alpha)

    randb = RandB(f_vals=f_vals, e_val_closures=clses, B=B)
    randb_mask_T, randb_e_vals = randb.sample_e_value(rng)
    _, randb_rejvec = apply_ebh(randb_e_vals, alpha)

    res = [
        {
            "method": "rand",
            "discoveries": randb_rejvec,
            "T": randb_mask_T,
            "B": B,
            **standard_args,
        },
        {
            "method": "prox-filt",
            "discoveries": sua_rejvec,
            "T": sua_mask_T,
            "B": B,
            **standard_args,
        },
        {
            "method": "active",
            "discoveries": act_rejvec,
            "T": act_mask_T,
            "B": B,
            **standard_args,
        },
        {
            "method": "all",
            "discoveries": apply_ebh(e_vals, alpha)[1],
            "T": None,
            "B": 1,
            **standard_args,
        },
    ]
    return res


def run_trial_args(single_args: List[Any]) -> List[dict]:
    """
    Wrapper function to run a trial with unpacked arguments.

    @param single_args: List of arguments for a single trial.
    @return: List of results for different methods.
    """
    return run_trial(*single_args)


def pos_cor_exp(
    seed: float,
    trials: int,
    K: int,
    alpha: float,
    pi: float,
    Bs: List[float],
    cs: List[float],
    rhos: List[float],
) -> pd.DataFrame:
    """
    Run positive correlation experiments.

    @param seed: Random seed.
    @param trials: Number of trials.
    @param K: Number of hypotheses.
    @param alpha: Significance level.
    @param pi: Proportion of alternative hypotheses.
    @param Bs: List of budget parameters.
    @param cs: List of c parameters.
    @param rhos: List of correlation coefficients.
    @return: DataFrame of experiment results.
    """
    arg_gen = [
        (K, alpha, rho, c, B, seed + i, pi, 0)
        for i, (c, rho, B, _) in enumerate(product(cs, rhos, Bs, range(trials)))
    ]

    res_list = [
        res
        for res_list in tqdm(
            ProcessPoolExecutor(max_workers=12).map(run_trial_args, arg_gen),
            desc="Pos. cor. trials",
            total=len(arg_gen),
        )
        for res in res_list
    ]
    df = pd.DataFrame.from_records(res_list)
    return df


def mixed_cor_exp(
    seed: float,
    trials: int,
    K: int,
    alpha: float,
    prop_neg: float,
    pi: float,
    Bs: List[float],
    cs: List[float],
    rhos: List[float],
) -> pd.DataFrame:
    """
    Run mixed correlation experiments.

    @param seed: Random seed.
    @param trials: Number of trials.
    @param K: Number of hypotheses.
    @param alpha: Significance level.
    @param prop_neg: Proportion of negative correlation.
    @param pi: Proportion of alternative hypotheses.
    @param Bs: List of budget parameters.
    @param cs: List of c parameters.
    @param rhos: List of correlation coefficients.
    @return: DataFrame of experiment results.
    """
    arg_gen = [
        (K, alpha, rho, c, B, seed + i, pi, prop_neg)
        for i, (c, rho, B, _) in enumerate(product(cs, rhos, Bs, range(trials)))
    ]

    res_list = [
        res
        for res_list in tqdm(
            ProcessPoolExecutor(max_workers=12).map(run_trial_args, arg_gen),
            desc="Pos. cor. trials",
            total=len(arg_gen),
        )
        for res in res_list
    ]
    df = pd.DataFrame.from_records(res_list)
    return df


def make_dir(file_path: str) -> None:
    """
    Create a directory if it does not exist.

    @param file_path: Path to the directory.
    """
    file_dir = os.path.dirname(file_path)
    if not os.path.exists(file_dir):
        os.makedirs(file_dir)


if __name__ == "__main__":
    seed = 322

    trials = 10
    K, alpha = 10000, 0.05
    rhos = np.arange(0.1, 1.1, 0.1)
    # rhos
    cs = [0.5]
    prop_neg = 0.3
    pi = 0.3
    Bs = [0.05, 0.1, 0.2, 0.4, 0.8]

    tasks = [
        {
            "name": "pos_cor",
            "df_fn": lambda: pos_cor_exp(seed, trials, K, alpha, pi, Bs, cs, rhos),
        },
        {
            "name": "mixed_cor",
            "df_fn": lambda: mixed_cor_exp(
                seed, trials, K, alpha, prop_neg, pi, Bs, cs, rhos
            ),
        },
    ]

    for task in tasks:
        # results_dir = f'results/gaussian_rho/{task["name"]}/'
        figure_dir = f'figures/gaussian_rho/{task["name"]}/'
        # make_dir(results_dir)
        make_dir(figure_dir)
        print(f"Writing exp. fig. to: {figure_dir}")
        df = task["df_fn"]()
        # df.to_hdf(f'{results_dir}/results.h5', key='results', mode='w')
        plot_true_discoveries(df, figure_dir)
