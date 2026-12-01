from typing import Optional, Tuple

import numpy as np
from scipy.optimize import minimize_scalar


class ActiveE:
    def __init__(
        self,
        f_vals: np.ndarray,
        e_val_closures,
        c: float = 0.5,
        sampling: str = "budgeted",
        alpha: float = 0.05,
        temp: float = 1,
        B: Optional[float] = None,
    ) -> "ActiveE":
        assert c > 0 and c <= 1
        self._c = c
        self._f_vals = f_vals
        self._e_val_closures = e_val_closures
        self._B = B
        self._temp = temp
        self._alpha = alpha
        self._sampling = sampling
        self._K = self._f_vals.shape[0]
        # no point having F even larger for e-BH
        self._max_f = self._K / self._alpha
        # no point having F smaller (already below 1 and 0 prob of sampling)
        self._min_f = self._c
        # Calculate normalized F/sampling probabilities
        clip_f = np.clip(self._f_vals, self._min_f, self._max_f)

        if sampling == "simple":
            self._norm_f = clip_f

        if sampling == "budgeted":
            assert B is not None
            soft_f = clip_f
            soft_f[soft_f <= 0.5 / alpha] = self._c
            init_p = np.mean(1 - (self._c / soft_f))

            def get_f(s):
                if init_p > B:
                    res = soft_f * s + ((1 - s) * self._c)
                else:
                    res = soft_f * s + (
                        (1 - s) * max(self._K / self._alpha, self._c / (1 - B))
                    )
                return res

            def optim_fn(s):
                # find maximum sampling boost still under budget B
                candidate_f = get_f(s)
                total_rate = np.sum(1 - (self._c / candidate_f))
                return np.abs(total_rate - (B * self._K))

            opt_res = minimize_scalar(
                optim_fn,
                method="bounded",
                bounds=(0, 1),
                options={"xatol": 1e-10, "maxiter": 2000},
            )

            self._norm_f = np.maximum(get_f(np.clip(opt_res.x, 0, 1)), self._c)

        self._p = 1 - self._c / self._norm_f
        # assert np.all(
        #     self._p >= 0
        # ), f"self._p: {self._p}\nself._norm_f: {self._norm_f}\nopt_res.x: {opt_res.x}"
        # if sampling == 'budgeted':
        #     assert np.mean(
        #         self._p
        #     ) <= B, f'True avg. prob: {np.mean(self._p)}\nExp. avg. prob: {B}'

    def sample_e_value(self, rng) -> Tuple[np.ndarray, np.ndarray]:
        T = rng.binomial(1, self._p)
        mask_T = T.astype(bool)
        K = self._K
        res = np.zeros(shape=(K,))
        # Set non-sampled e-values to F
        res[~mask_T] = self._norm_f[~mask_T]
        # Set sampled e-values to (1 - c) * E
        e_values = np.array(
            [self._e_val_closures[i]() for i in range(K) if mask_T[i]]
        ) * (1 - self._c)
        res[mask_T] = e_values

        return mask_T, res


class SampleTopB:
    def __init__(self, alpha: float, f_vals: np.ndarray, e_val_closures, B: float):
        self._alpha = alpha
        self._f_vals = f_vals
        self._e_val_closures = e_val_closures
        self._B = B
        self._top_ct = int(np.floor(B * len(self._f_vals)))

    def sample_e_value(self, rng):
        if self._B is None:
            # Query hypotheses with proxies above 1 / alpha
            mask_T = self._f_vals >= (1 / self._alpha)
        else:
            # Query hypotheses with B largest proxies
            top_indices = np.argsort(self._f_vals)[-self._top_ct :]
            mask_T = np.zeros(self._f_vals.shape).astype(bool)
            mask_T[top_indices] = True
        K = self._f_vals.shape[0]
        res = np.zeros(shape=(K,))
        res[~mask_T] = 1
        e_values = np.array([self._e_val_closures[i]() for i in range(K) if mask_T[i]])
        res[mask_T] = e_values
        return mask_T, res


class RandB:
    def __init__(self, f_vals: np.ndarray, e_val_closures, B: float):
        self._f_vals = f_vals
        self._e_val_closures = e_val_closures
        self._B = B

    def sample_e_value(self, rng):
        K = self._f_vals.shape[0]
        mask_T = rng.binomial(1, self._B, size=(K,)).astype(bool)
        res = np.zeros(shape=(K,))
        res[~mask_T] = 1
        e_values = np.array([self._e_val_closures[i]() for i in range(K) if mask_T[i]])
        res[mask_T] = e_values
        return mask_T, res


def apply_ebh(
    e_values: np.ndarray, alpha: float, ext_rand: Optional[np.ndarray] = None
):
    """
    Applying the e-BH procedure
    :param e_values: array of e-values
    :param alpha: level of FDR control/level of e-BH
    :param ext_rand: array of (positive) random variables in [0, 1] used to increase power through randomization. Should each be drawn from a superuniform distribution (under the null). No randomization improvement is applied if left at None.
    """
    sorted_e_values = np.sort(e_values)
    K = len(sorted_e_values)
    test_level = 1 / alpha
    for i in range(K):
        test_level = K / (min(K - i + 1, K) * alpha)
        if sorted_e_values[i] >= test_level:
            break
    if ext_rand is not None:
        e_values = e_values / ext_rand
    rejvec = e_values >= test_level
    return test_level, rejvec
