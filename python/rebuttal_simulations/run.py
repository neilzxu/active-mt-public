"""Rebuttal simulation suite. See README.md for assumptions and cost accounting."""
import argparse
import hashlib
import json
import os
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.special import expit, ndtr, ndtri
from scipy.optimize import brentq
from scipy.stats import t as student_t

ALPHA = .05
EPS = np.finfo(float).eps


def bh(p, alpha=ALPHA, by=False):
    p = np.asarray(p)
    if not np.all(np.isfinite(p)) or np.any((p < 0) | (p > 1)):
        raise ValueError('Invalid p-value input')
    k = len(p)
    level = alpha / np.sum(1 / np.arange(1, k + 1)) if by else alpha
    order = np.sort(p)
    hits = np.flatnonzero(order <= level * np.arange(1, k + 1) / k)
    return p <= order[hits[-1]] if len(hits) else np.zeros(k, dtype=bool)


def ebh(e, alpha=ALPHA):
    e = np.asarray(e)
    if not np.all(np.isfinite(e)) or np.any(e < 0):
        raise ValueError('Invalid e-value input')
    k = len(e)
    order = np.sort(e)[::-1]
    hits = np.flatnonzero(order >= k / (alpha * np.arange(1, k + 1)))
    return e >= order[hits[-1]] if len(hits) else np.zeros(k, dtype=bool)


def active_p(q, p, gamma, uniform):
    if not 0 <= gamma < 1:
        raise ValueError('gamma outside p-value range')
    prob = 1 - gamma * q
    mask = uniform < prob
    return np.where(mask, np.minimum(p / (1 - gamma), 1), q), mask, prob


def active_e(f, e, gamma, uniform):
    gamma = np.asarray(gamma)
    if np.any((gamma <= 0) | (gamma > 1)):
        raise ValueError('gamma outside e-value range')
    prob = np.maximum(1 - np.divide(gamma, f, out=np.full_like(f, np.inf), where=f>0), 0)
    mask = uniform < prob
    return np.where(mask, (1 - gamma) * e, f), mask, prob


def density_p(q, p, f, lower, eta, uniform):
    if np.any(f <= 0) or lower < 0 or np.any(lower > f * (1 + 1e-12)):
        raise ValueError('Invalid density or lower bound')
    prob = np.clip(1 - eta * lower / f, 0, 1)
    mask = uniform < prob
    return np.where(mask, p, q), mask, prob


def e_gamma_at_budget(f, budget):
    """Only tune gamma where the original rule can reach the budget."""
    minimum = np.maximum(1 - 1 / f, 0).mean()
    if budget < minimum - 1e-10:
        return None
    if budget >= 1:
        return 1e-12
    return brentq(lambda g: np.maximum(1 - g / f, 0).mean() - budget,
                  1e-12, 1, xtol=1e-10)


def loo_e_gamma_at_budget(f, budget):
    """Each gamma_i solves the proxy budget equation excluding F_i.

    Sorted suffix sums evaluate all leave one out query curves together. A
    vectorized bisection avoids a separate numerical optimizer for every index.
    Infeasible rows return gamma=1 (validity is retained, budget may be exceeded).
    """
    f = np.asarray(f, dtype=float)
    if f.ndim != 1 or len(f) < 2 or np.any(~np.isfinite(f)) or np.any(f < 0):
        raise ValueError('Need at least two finite nonnegative proxies')
    if not 0 <= budget <= 1:
        raise ValueError('Budget outside [0,1]')
    ordered = np.sort(f)
    inverse = np.divide(1., ordered, out=np.zeros_like(ordered), where=ordered>0)
    suffix = np.r_[np.cumsum(inverse[::-1])[::-1], 0.]
    def rate(gamma):
        idx = np.searchsorted(ordered, gamma, side='right')
        total = (len(f)-idx) - gamma*suffix[idx]
        own = np.maximum(1-np.divide(gamma, f, out=np.full_like(f, np.inf), where=f>0), 0)
        return (total-own)/(len(f)-1)
    lower = np.zeros_like(f)
    upper = np.ones_like(f)
    feasible = rate(upper) <= budget + 1e-12
    for _ in range(42):
        mid = (lower+upper)/2
        too_many = rate(mid) > budget
        lower = np.where(too_many, mid, lower)
        upper = np.where(too_many, upper, mid)
    gamma = np.where(feasible, np.maximum(upper, 1e-12), 1.)
    return gamma, feasible


def gaussian_e_budget(gamma, pi, mu, quality, bias=0., proxy_sd=1.5):
    """Exact query probability for F=exp(2X-2), X normal with sd=1.5."""
    threshold = (np.log(gamma) + 2) / 2
    def rate(mean):
        tail = ndtr((mean - threshold) / proxy_sd)
        truncated_inverse = np.exp(2 - 2 * mean + 2 * proxy_sd**2) * ndtr(
            (mean - 2 * proxy_sd**2 - threshold) / proxy_sd)
        return tail - gamma * truncated_inverse
    return float((1 - pi) * rate(bias) + pi * rate(bias + quality * mu))


def population_e_gamma(budget, pi, mu, quality):
    fn = lambda g: gaussian_e_budget(g, pi, mu, quality) - budget
    if fn(1) > 1e-10:
        return None
    return brentq(fn, 1e-12, 1, xtol=1e-10)


def gaussian_p_budget(gamma, pi, mu, quality, bias=0., proxy_sd=1.5):
    scale = np.sqrt(1 + proxy_sd**2)
    meanq = (1 - pi) * ndtr(-bias / scale) + pi * ndtr(-(bias + quality * mu) / scale)
    return float(1 - gamma * meanq)


def beta_density_budget(qtrain, method, pi, alt_shape, eta):
    # Expected rate conditional on the independent calibration sample.
    if method in ('known', 'parametric'):
        shape = .5 if method == 'known' else -len(qtrain) / np.log(np.maximum(qtrain, np.finfo(float).tiny)).sum()
        if shape > 1:
            return 1.
        moment = (1 - pi) * .5 / (1.5 - shape) + pi * alt_shape / (alt_shape + 1 - shape)
        return float(1 - eta * moment)
    bins = 20
    edges = np.linspace(0, 1, bins + 1)
    counts, _ = np.histogram(qtrain, bins=edges)
    heights = bins * (counts + .5) / (len(qtrain) + .5 * bins)
    masses = (1 - pi) * np.diff(edges ** .5) + pi * np.diff(edges ** alt_shape)
    return float(1 - eta * np.sum(masses * heights.min() / heights))


def gaussian(rng, k, pi, mu, quality, rho, bias=0., iid=False):
    alt = rng.random(k) < pi if iid else np.arange(k) < round(k * pi)
    zq = rng.standard_normal(k)
    zp = rho * zq + np.sqrt(1 - rho * rho) * rng.standard_normal(k)
    x = 1.5 * zq + bias + quality * mu * alt
    z = zp + mu * alt
    p, q = ndtr(-z), ndtr(-x)
    # Fixed lambda=2; no evaluation-data choice of the true e-value.
    e, f = np.exp(2 * z - 2), np.exp(2 * x - 2)
    return alt, p, q, e, f, x, z


def record(rows, cfg, rep, method, values, alt, mask, prob, *, kind='p',
           by=False, calibration_true=0, calibration_proxy=0, fit_seconds=0,
           matched_to='', gamma=np.nan, eta=np.nan, extra=None):
    reject = ebh(values) if kind == 'e' else bh(values, by=by)
    total = reject.sum()
    false = np.sum(reject & ~alt)
    true = np.sum(reject & alt)
    nalt = alt.sum()
    nnull = (~alt).sum()
    row = dict(cfg, replicate=rep, method=method, matched_to=matched_to,
               fdp=false / max(total, 1), power=true / nalt if nalt else np.nan,
               discoveries=int(total), true_discoveries=int(true),
               false_discoveries=int(false), query_rate=float(mask.mean()),
               expected_query_rate=float(np.mean(prob)),
               alt_query_rate=float(mask[alt].mean()) if nalt else np.nan,
               null_query_rate=float(mask[~alt].mean()) if nnull else np.nan,
               evaluation_queries=int(mask.sum()), calibration_true=calibration_true,
               calibration_proxy=calibration_proxy,
               total_true_queries=int(mask.sum()) + calibration_true,
               total_true_query_rate=float(mask.mean()) + calibration_true / len(alt),
               fit_seconds=fit_seconds, gamma=gamma, eta=eta,
               null_rejection_005=float(np.mean(values[~alt] <= .05))
               if kind == 'p' and nnull else np.nan)
    if extra:
        row.update(extra)
    rows.append(row)


def random_record(rows, cfg, rep, alt, p, e, budget, uniform, match, *,
                  kind='p', by=False, calibration_true=0):
    mask = uniform < budget
    values = np.where(mask, e, 0) if kind == 'e' else np.where(mask, p, 1)
    name = 'random_e' if kind == 'e' else ('random_BY' if by else 'random_BH')
    record(rows, cfg, rep, name, values, alt, mask, budget, kind=kind, by=by,
           matched_to=match, calibration_true=calibration_true)


def full_record(rows, cfg, rep, alt, p, e=None, by=False):
    mask = np.ones(len(alt), dtype=bool)
    record(rows, cfg, rep, 'full_BY' if by else 'full_BH', p, alt, mask, 1, by=by)
    if e is not None:
        record(rows, cfg, rep, 'full_e', e, alt, mask, 1, kind='e')


def power_study(cfg, reps, rng):
    rows = []
    for rep in range(reps):
        alt, p, q, e, f, _, _ = gaussian(rng, cfg['k'], cfg['pi'], cfg['mu'],
                                         cfg['quality'], cfg['rho'])
        u = rng.random(cfg['k'])
        full_record(rows, cfg, rep, alt, p, e)
        full_record(rows, cfg, rep, alt, p, by=True)
        for gamma in (.1, .5, .9):
            pa, pm, pp = active_p(q, p, gamma, u)
            name = f'active_p_g{gamma:g}'
            record(rows, cfg, rep, name, pa, alt, pm, pp, gamma=gamma)
            budget = gaussian_p_budget(gamma, cfg['pi'], cfg['mu'], cfg['quality'])
            random_record(rows, cfg, rep, alt, p, e, budget, u, name)
            record(rows, cfg, rep, name + '_BY', pa, alt, pm, pp, by=True, gamma=gamma)
            random_record(rows, cfg, rep, alt, p, e, budget, u, name + '_BY', by=True)
            # Same expected budget and same underlying statistic for p/e comparison.
            eg = population_e_gamma(budget, cfg['pi'], cfg['mu'], cfg['quality'])
            if eg is not None:
                ea, em, ep = active_e(f, e, eg, u)
                ename = f'active_e_at_p_g{gamma:g}'
                record(rows, cfg, rep, ename, ea, alt, em, ep, kind='e', gamma=eg)
                random_record(rows, cfg, rep, alt, p, e, budget, u, ename, kind='e')
        # Native e-value curve at fixed gamma, including lower achievable costs.
        for gamma in (.1, .5, .9):
            ea, em, ep = active_e(f, e, gamma, u)
            name = f'active_e_g{gamma:g}'
            record(rows, cfg, rep, name, ea, alt, em, ep, kind='e', gamma=gamma)
            budget = gaussian_e_budget(gamma, cfg['pi'], cfg['mu'], cfg['quality'])
            random_record(rows, cfg, rep, alt, p, e, budget, u, name, kind='e')
    return rows


def growth_gamma(f, e):
    grid = np.r_[np.linspace(.01, .95, 40), .99, .999]
    best, best_val = None, -np.inf
    for g in grid:
        query = np.maximum(1 - g / f, 0)
        objective = np.mean((1 - query) * np.log(f) + query * (np.log1p(-g) + np.log(e)))
        if objective > best_val:
            best, best_val = g, objective
    return best


def tuning_budget_targets(pi, mu, quality):
    """Prespecified targets, safely above the model's minimum expected rate.

    The population floor only selects the simulation grid; gamma_i itself is
    chosen from the other observed proxies, without population information.
    """
    floor = gaussian_e_budget(1., pi, mu, quality)
    return [b for b in (.2, .3, .4, .5, .6, .75, .9, .97) if b >= floor+.025]


def tuning_study(cfg, reps, rng):
    rows = []
    budgets = tuning_budget_targets(cfg['pi'], cfg['mu'], cfg['quality'])
    _, _, _, oracle_e, oracle_f, _, _ = gaussian(
        rng, 200000, cfg['pi'], cfg['mu'], cfg['quality'], cfg['rho'])
    oracle = growth_gamma(oracle_f, oracle_e)
    reference_rng = np.random.default_rng(rng.integers(0, 2**63))
    reference_rates = {b:[] for b in budgets}
    for _ in range(200):
        ref_f = gaussian(reference_rng, cfg['k'], cfg['pi'], cfg['mu'],
                         cfg['quality'], cfg['rho'])[4]
        for budget in budgets:
            ref_gamma, _ = loo_e_gamma_at_budget(ref_f, budget)
            reference_rates[budget].append(np.maximum(1-ref_gamma/ref_f, 0).mean())
    random_budgets = {b:float(np.mean(v)) for b,v in reference_rates.items()}
    reference_se = {b:float(np.std(v,ddof=1)/np.sqrt(len(v))) for b,v in reference_rates.items()}
    for rep in range(reps):
        alt, p, q, e, f, _, _ = gaussian(rng, cfg['k'], cfg['pi'], cfg['mu'],
                                        cfg['quality'], cfg['rho'])
        u = rng.random(cfg['k'])
        full_record(rows, cfg, rep, alt, p, e)
        for budget in budgets:
            gamma, feasible = loo_e_gamma_at_budget(f, budget)
            ea, mask, prob = active_e(f,e,gamma,u)
            name = f'loo_budget_B{budget:g}'
            record(rows,cfg,rep,name,ea,alt,mask,prob,kind='e',gamma=float(gamma.mean()),
                   extra={'budget_target':budget,'loo_feasible_fraction':float(feasible.mean()),
                          'gamma_min':float(gamma.min()),'gamma_max':float(gamma.max()),
                          'random_reference_budget':random_budgets[budget],
                          'random_reference_budget_se':reference_se[budget]})
            random_record(rows,cfg,rep,alt,p,e,random_budgets[budget],u,name,kind='e')
        # Retain paired log growth tuning for a compact table addressing R1(iv).
        choices = [('fixed',.5,0),('population_growth_oracle',oracle,0)]
        for size in (200,1000):
            _, _, _, pilot_e, pilot_f, _, _ = gaussian(
                rng,size,cfg['pi'],cfg['mu'],cfg['quality'],cfg['rho'],iid=True)
            choices.append((f'pilot_growth_{size}',growth_gamma(pilot_f,pilot_e),size))
        for name,g,size in choices:
            ea,mask,prob=active_e(f,e,g,u)
            record(rows,cfg,rep,name,ea,alt,mask,prob,kind='e',gamma=g,
                   calibration_true=size,calibration_proxy=size)
            budget=gaussian_e_budget(g,cfg['pi'],cfg['mu'],cfg['quality'])
            random_record(rows,cfg,rep,alt,p,e,budget,u,name,kind='e',calibration_true=size)
            random_record(rows,cfg,rep,alt,p,e,min(budget+size/cfg['k'],1),u,
                          name+'_total_cost',kind='e')
    return rows


def beta_family(rng, k, pi, alt_shape, rho, null_shape=.5, iid=False):
    alt = rng.random(k) < pi if iid else np.arange(k) < round(k * pi)
    zq = rng.standard_normal(k)
    zp = rho * zq + np.sqrt(1 - rho * rho) * rng.standard_normal(k)
    uq, up = np.clip(ndtr(-zq), EPS, 1 - EPS), np.clip(ndtr(-zp), EPS, 1 - EPS)
    q = uq ** np.where(alt, 1 / alt_shape, 1 / null_shape)
    p = up ** np.where(alt, 5, 1)
    return alt, p, q


def fit_density(qtrain, qeval, method):
    if method == 'parametric':
        shape = -len(qtrain) / np.log(np.maximum(qtrain, np.finfo(float).tiny)).sum()
        dens = shape * qeval ** (shape - 1)
        lower = shape if shape <= 1 else 0
        return dens, lower
    bins = 20
    counts, _ = np.histogram(qtrain, bins=np.linspace(0, 1, bins + 1))
    heights = bins * (counts + .5) / (len(qtrain) + .5 * bins)
    index = np.minimum((qeval * bins).astype(int), bins - 1)
    return heights[index], heights.min()


def density_study(cfg, reps, rng):
    rows = []
    for rep in range(reps):
        alt, p, q = beta_family(rng, cfg['k'], cfg['pi'], cfg['alt_shape'], cfg['rho'])
        _, _, qt = beta_family(rng, cfg['calibration_n'], cfg['contamination'],
                                cfg['alt_shape'], cfg['rho'], iid=True)
        u = rng.random(cfg['k'])
        full_record(rows, cfg, rep, alt, p)
        fits = [('known', .5 / np.sqrt(q), .5, 0.)]
        for method in ('parametric', 'histogram'):
            start = time.perf_counter()
            f, lower = fit_density(qt, q, method)
            fits.append((method, f, lower, time.perf_counter() - start))
        for method, f, lower, duration in fits:
            for eta in (.5, 1.):
                values, mask, prob = density_p(q, p, f, lower, eta, u)
                name = f'density_{method}_eta{eta:g}'
                record(rows, cfg, rep, name, values, alt, mask, prob,
                       calibration_proxy=cfg['calibration_n'] if method != 'known' else 0,
                       fit_seconds=duration, eta=eta, extra={'density_lower': lower})
                budget = beta_density_budget(qt, method, cfg['pi'], cfg['alt_shape'], eta)
                random_record(rows, cfg, rep, alt, p, None, budget, u, name)
        values, mask, prob = active_p(q, p, .5, u)
        record(rows, cfg, rep, 'active_p_g0.5', values, alt, mask, prob, gamma=.5)
        meanq = (1 - cfg['pi']) / 3 + cfg['pi'] * cfg['alt_shape'] / (cfg['alt_shape'] + 1)
        random_record(rows, cfg, rep, alt, p, None, 1 - .5 * meanq, u, 'active_p_g0.5')
    return rows


def fit_conditional(x, z):
    xc, zc = x - x.mean(), z - z.mean()
    slope = np.dot(xc, zc) / np.dot(xc, xc)
    intercept = z.mean() - slope * x.mean()
    sd = np.sqrt(np.sum((z - intercept - slope * x) ** 2) / (len(x) - 2))
    return intercept, slope, sd


def joint_study(cfg, reps, rng):
    """Existing Beta marginals, with a Gaussian copula and latent regression fit."""
    rows = []
    for rep in range(reps):
        alt, p, q = beta_family(rng, cfg['k'], cfg['pi'], .2, cfg['rho'],
                                null_shape=cfg['eval_null_shape'])
        _, pt, qt = beta_family(rng, cfg['calibration_n'], cfg['contamination'],
                                .2, cfg['rho'], iid=True)
        # Under the calibration null, Q**.5 and P are uniform. The transformations
        # below therefore yield a bivariate standard normal pair under that law.
        xt = ndtri(np.clip(qt**.5, EPS, 1-EPS))
        zt = ndtri(np.clip(pt, EPS, 1-EPS))
        xfit = ndtri(np.clip(q**.5, EPS, 1-EPS))
        xoracle = ndtri(np.clip(q**cfg['eval_null_shape'], EPS, 1-EPS))
        start = time.perf_counter()
        intercept, slope, sd = fit_conditional(xt, zt)
        duration = time.perf_counter() - start
        noise = rng.standard_normal(cfg['k'])
        u = rng.random(cfg['k'])
        oracle = ndtr(cfg['rho'] * xoracle + np.sqrt(1-cfg['rho']**2) * noise)
        fitted = ndtr(intercept + slope * xfit + sd * noise)
        wrong = ndtr(noise)  # Wrong conditional law, but a valid uniform marginal.
        full_record(rows, cfg, rep, alt, p)
        n = cfg['calibration_n']
        # Charge the oracle the same calibration count to isolate fit error.
        for budget in sorted(set([n/cfg['k'], .25, .5, .75])):
            if budget < n/cfg['k']:
                continue
            rate = budget - n/cfg['k']
            mask = u < rate
            for method, reconstructed in [('oracle', oracle), ('estimated', fitted),
                                            ('wrong_independence', wrong)]:
                values = np.where(mask, p, reconstructed)
                name = f'joint_{method}_B{budget:g}'
                record(rows, cfg, rep, name, values, alt, mask, rate,
                       calibration_true=n, calibration_proxy=n,
                       fit_seconds=duration if method == 'estimated' else 0,
                       extra={'target_total_budget': budget})
                random_record(rows, cfg, rep, alt, p, None, budget, u, name)
    return rows


def proximal_statistics(rng, k, n, pi, confounding, effect=.4):
    """Exactly identified proximal IV: h(A,W)=tau*A+b*W. Independent families."""
    alt = np.arange(k) < round(k * pi)
    misleading = (~alt) & (np.arange(k) % 2 == 0)
    b = np.where(misleading, 1.5, .2)
    latent = rng.standard_normal((k, n))
    a = (rng.random((k, n)) < expit(confounding * latent)).astype(float)
    z = latent + .5 * rng.standard_normal((k, n))
    w = latent + .5 * rng.standard_normal((k, n))
    y = effect * alt[:, None] * a + b[:, None] * latent + rng.standard_normal((k, n))
    ac, yc = a - a.mean(1)[:, None], y - y.mean(1)[:, None]
    ols_slope = (ac * yc).sum(1) / (ac * ac).sum(1)
    ols_res = yc - ols_slope[:, None] * ac
    ols_se = np.sqrt((ols_res ** 2).sum(1) / (n - 2) / (ac * ac).sum(1))
    q = 2 * student_t.sf(np.abs(ols_slope / ols_se), n - 2)
    h = np.stack([np.ones_like(a), a, z], axis=-1)
    x = np.stack([np.ones_like(a), a, w], axis=-1)
    hx = np.einsum('kni,knj->kij', h, x)
    inv = np.linalg.inv(hx)
    coef = np.einsum('kij,kj->ki', inv, np.einsum('kni,kn->ki', h, y))
    residual = y - np.einsum('kni,ki->kn', x, coef)
    # Influence of the treatment coefficient; accounts for first-stage estimation.
    influence = np.einsum('ki,kni->kn', inv[:, 1, :], h) * residual
    se = np.sqrt(np.sum(influence ** 2, axis=1) * n / (n - 3))
    p = 2 * ndtr(-np.abs(coef[:, 1] / se))
    extra = dict(proxy_true_correlation=float(np.corrcoef(q, p)[0, 1]),
                 proximal_null_rejection_005=float(np.mean(p[~alt] <= .05)),
                 proximal_null_mean_estimate=float(coef[~alt, 1].mean()),
                 proximal_null_mean_se=float(se[~alt].mean()))
    return alt, p, q, misleading, extra


def proximal_study(cfg, reps, rng):
    rows = []
    # Independent population reference determines the fixed random-query budgets.
    # It is a simulation comparator aid, not a calibration input to the method.
    reference_q = np.concatenate([proximal_statistics(rng, 1000, cfg['n'], cfg['pi'], cfg['confounding'], effect=cfg.get('effect', .4))[2]
                                  for _ in range(20)])
    meanq = reference_q.mean()
    for rep in range(reps):
        alt, p, q, misleading, diagnostics = proximal_statistics(
            rng, cfg['k'], cfg['n'], cfg['pi'], cfg['confounding'], effect=cfg.get('effect', .4))
        # Disjoint presumed-null proxy calibration, no expensive proximal fit charged.
        _, _, qt, _, _ = proximal_statistics(rng, 200, cfg['n'], 0, cfg['confounding'])
        u = rng.random(cfg['k'])
        full_record(rows, cfg, rep, alt, p)
        full_record(rows, cfg, rep, alt, p, by=True)
        record(rows, cfg, rep, 'proxy_only_BH_invalid', q, alt,
               np.zeros(cfg['k'], dtype=bool), 0, extra=diagnostics)
        for gamma in (.1, .5, .9):
            values, mask, prob = active_p(q, p, gamma, u)
            extra = dict(diagnostics, misleading_null_query_rate=float(mask[misleading].mean()),
                         other_null_query_rate=float(mask[(~alt) & ~misleading].mean()))
            name = f'active_p_g{gamma:g}'
            for by in (False, True):
                label = name + ('_BY' if by else '')
                record(rows, cfg, rep, label, values, alt, mask, prob, by=by, gamma=gamma, extra=extra)
                random_record(rows, cfg, rep, alt, p, None, 1 - gamma * meanq, u, label, by=by)
        start = time.perf_counter()
        f, lower = fit_density(qt, q, 'histogram')
        duration = time.perf_counter() - start
        values, mask, prob = density_p(q, p, f, lower, 1, u)
        record(rows, cfg, rep, 'density_histogram_same_data', values, alt, mask, prob,
               calibration_proxy=200, fit_seconds=duration, extra=diagnostics)
        ref_f, ref_lower = fit_density(qt, reference_q, 'histogram')
        budget = np.mean(1 - ref_lower / ref_f)
        random_record(rows, cfg, rep, alt, p, None, budget, u, 'density_histogram_same_data')
    return rows


STUDIES = dict(power=power_study, tuning=tuning_study, density=density_study,
               joint=joint_study, proximal=proximal_study)


def configurations(study, k):
    """Focused extension of the manuscript Gaussian and Beta settings."""
    from itertools import product
    base = dict(study=study, k=k, design='appendix_v2')
    if study == 'power':
        cases = [dict(base, pi=pi, mu=3.5, quality=q, rho=r)
                 for pi, q, r in product((.05, .2), (-1., 0., 1.), (0., .5))]
        return cases + [dict(base, pi=0., mu=3.5, quality=0., rho=r) for r in (0., .5)]
    if study == 'tuning':
        return [dict(base, pi=pi, mu=3.5, quality=q, rho=.5, pilot_design='iid', budget_tuning='leave_one_out_curve')
                for pi, q in product((.05, .2), (-1., 0., 1.))]
    if study == 'density':
        cases = [dict(base, pi=.2, alt_shape=.2, rho=r, calibration_n=n, contamination=c)
                 for r, n, c in product((0., .5), (250, 1000), (0., .1, .2))]
        return cases + [dict(base, pi=0., alt_shape=.2, rho=r, calibration_n=250, contamination=c)
                        for r, c in product((0., .5), (0., .2))]
    if study == 'joint':
        cases = [dict(base, pi=.2, rho=.5, calibration_n=n, contamination=c, eval_null_shape=a)
                 for n, c, a in product((250, 1000), (0., .1, .2), (.5, .2))]
        return cases + [dict(base, pi=0., rho=.5, calibration_n=1000,
                            contamination=c, eval_null_shape=a)
                        for c, a in product((0., .2), (.5, .2))]
    if study == 'proximal':
        return [dict(base, k=min(k, 500), pi=pi, n=1000, confounding=c, effect=.2)
                for pi, c in product((0., .2), (0., .75, 1.5))]
    raise ValueError(study)


def config_id(cfg):
    return hashlib.sha256(json.dumps(cfg, sort_keys=True).encode()).hexdigest()[:12]


def execute_job(job):
    cfg, reps, seed, output = job
    identity = config_id(cfg)
    path = Path(output) / cfg['study'] / (identity + '.csv.gz')
    path.parent.mkdir(parents=True, exist_ok=True)
    metadata = path.with_suffix('.json')
    if path.exists() and metadata.exists():
        saved = json.loads(metadata.read_text())
        if (saved['replicates'] == reps and saved['seed'] == seed
                and saved.get('source_sha256') == hashlib.sha256(Path(__file__).read_bytes()).hexdigest()):
            return f"{cfg['study']} {identity}: reused {reps} replicates"
        raise RuntimeError(f'Existing output has a different run configuration: {path}')
    rng = np.random.default_rng(np.random.SeedSequence([seed, int(identity, 16)]))
    start = time.perf_counter()
    rows = STUDIES[cfg['study']](cfg, reps, rng)
    df = pd.DataFrame(rows)
    tmp = path.with_name(identity + '.tmp.csv.gz')
    df.to_csv(tmp, index=False, compression='gzip')
    tmp.replace(path)
    metadata.write_text(json.dumps(dict(configuration=cfg, replicates=reps, seed=seed,
                                         elapsed_seconds=time.perf_counter() - start,
                                         rows=len(df), source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()), indent=2) + '\n')
    return f"{cfg['study']} {identity}: {reps} replicates, {len(df)} rows, {time.perf_counter()-start:.1f}s"


def summarize(output):
    frames, pairs = [], []
    measures = ['fdp', 'power', 'query_rate', 'expected_query_rate', 'alt_query_rate',
                'null_query_rate', 'total_true_query_rate', 'fit_seconds',
                'null_rejection_005', 'gamma', 'misleading_null_query_rate',
                'other_null_query_rate', 'proximal_null_rejection_005',
                'proxy_true_correlation', 'proximal_null_mean_estimate', 'proximal_null_mean_se',
                'loo_feasible_fraction', 'gamma_min', 'gamma_max',
                'random_reference_budget', 'random_reference_budget_se', 'budget_target']
    for study in STUDIES:
        for path in sorted((Path(output) / study).glob('*.csv.gz')):
            meta = json.loads(path.with_suffix('.json').read_text())
            cfg = meta['configuration']
            df = pd.read_csv(path).fillna({'matched_to': ''})
            for (method, match), group in df.groupby(['method', 'matched_to'], dropna=False):
                row = dict(cfg, config_id=config_id(cfg), method=method, matched_to=match,
                           replicates=len(group), calibration_true=group.calibration_true.iloc[0],
                           calibration_proxy=group.calibration_proxy.iloc[0])
                for col in measures:
                    if col in group:
                        values = group[col].dropna()
                        row[col + '_mean'] = values.mean() if len(values) else np.nan
                        row[col + '_se'] = values.std(ddof=1) / np.sqrt(len(values)) if len(values) > 1 else np.nan
                frames.append(row)
                if match and match in set(df.method):
                    active = df[df.method == match].set_index('replicate')
                    random = group.set_index('replicate')
                    prow = dict(cfg, config_id=config_id(cfg), active=match, baseline=method,
                                replicates=len(group))
                    for col in ('power', 'fdp', 'total_true_query_rate'):
                        diff = active[col] - random[col]
                        prow[col + '_difference'] = diff.mean()
                        prow[col + '_difference_se'] = diff.std(ddof=1) / np.sqrt(diff.notna().sum())
                    pairs.append(prow)
    summary = pd.DataFrame(frames)
    summary.to_csv(Path(output) / 'summary.csv', index=False)
    pd.DataFrame(pairs).to_csv(Path(output) / 'paired_comparisons.csv', index=False)
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--studies', nargs='+', choices=list(STUDIES), default=list(STUDIES))
    parser.add_argument('--replicates', type=int, default=2000)
    parser.add_argument('--hypotheses', type=int, default=5000)
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--seed', type=int, default=20261024)
    parser.add_argument('--output', type=Path, default=Path(__file__).parent / 'results' / 'appendix_v2')
    parser.add_argument('--smoke', action='store_true', help='One configuration per study; use a separate output directory')
    parser.add_argument('--summarize-only', action='store_true')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.summarize_only:
        summarize(args.output)
        return
    configs = []
    for study in args.studies:
        selected = configurations(study, args.hypotheses)
        configs.extend(selected[:1] if args.smoke else selected)
    manifest = dict(replicates=args.replicates, seed=args.seed, alpha=ALPHA,
                    configurations=configs, python=sys.version, numpy=np.__version__,
                    scipy=scipy.__version__, pandas=pd.__version__, platform=platform.platform(),
                    workers=args.workers, source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (args.output / ('manifest_' + '_'.join(args.studies) + '.json')).write_text(json.dumps(manifest, indent=2) + '\n')
    jobs = [(cfg, args.replicates, args.seed, str(args.output)) for cfg in configs]
    print(f'Running {len(jobs)} configurations x {args.replicates} replicates with {args.workers} workers', flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(execute_job, job) for job in jobs]
        for i, future in enumerate(as_completed(futures), 1):
            print(f'[{i}/{len(jobs)}] {future.result()}', flush=True)
    summarize(args.output)
    print(f'Results saved to {args.output.resolve()}', flush=True)


if __name__ == '__main__':
    main()
