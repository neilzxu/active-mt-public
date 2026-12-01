"""Meaningful checks of thresholds, validity, matching and proximal SEs."""
import unittest
import numpy as np
from scipy.special import ndtr
from run import (bh, ebh, active_p, active_e, density_p, e_gamma_at_budget,
                 gaussian, fit_density, proximal_statistics, fit_conditional, gaussian_e_budget, gaussian_p_budget, population_e_gamma, beta_density_budget)


class Rules(unittest.TestCase):
    def test_ebh_thresholds(self):
        # Three hypotheses, alpha=.05: thresholds 60,30,20.
        np.testing.assert_array_equal(ebh([60, 0, 0]), [True, False, False])
        np.testing.assert_array_equal(ebh([59, 0, 0]), [False, False, False])
        np.testing.assert_array_equal(ebh([30, 30, 0]), [True, True, False])
        np.testing.assert_array_equal(ebh([20, 20, 20]), [True, True, True])
        np.testing.assert_array_equal(ebh([0, 0, 0]), [False, False, False])

    def test_bh_thresholds(self):
        np.testing.assert_array_equal(bh([.01, .03, .9]), [True, True, False])
        np.testing.assert_array_equal(bh([.02, .5, .9]), [False, False, False])
        np.testing.assert_array_equal(bh([.01, .03, .9], by=True), [False, False, False])

    def test_p_branches(self):
        out, mask, prob = active_p(np.array([.2, .8]), np.array([.1, .9]), .5, np.array([0., .9]))
        np.testing.assert_allclose(out, [.2, .8])
        np.testing.assert_allclose(prob, [.9, .6])
        np.testing.assert_array_equal(mask, [True, False])

    def test_e_branches(self):
        out, mask, prob = active_e(np.array([.1, 2.]), np.array([100., 4.]), .5, np.array([0., 0.]))
        np.testing.assert_allclose(out, [.1, 2.])
        np.testing.assert_allclose(prob, [0., .75])
        np.testing.assert_array_equal(mask, [False, True])

    def test_null_validity_and_density_dependence_failure(self):
        rng = np.random.default_rng(71)
        alt, p, q, e, f, _, _ = gaussian(rng, 500000, 0, 0, 0, .6)
        u = rng.random(len(p))
        pa, _, _ = active_p(q, p, .5, u)
        ea, _, _ = active_e(f, e, .5, u)
        self.assertLessEqual(np.mean(pa <= .05), .052)
        # Evaluate conditional expectation without high-variance Bernoulli draws.
        prob = np.maximum(1 - .5 / f, 0)
        self.assertLessEqual(np.mean((1 - prob) * f + prob * .5 * e), 1.03)
        q = rng.random(500000) ** 2
        p = rng.random(500000)
        dp, _, _ = density_p(q, p, .5 / np.sqrt(q), .5, 1, rng.random(len(q)))
        self.assertAlmostEqual(np.mean(dp <= .05), .05, delta=.002)
        # Exactly the same null draws break the density theorem's independence.
        dp, _, _ = density_p(q, np.sqrt(q), .5 / np.sqrt(q), .5, 1, rng.random(len(q)))
        self.assertGreater(np.mean(dp <= .05), .06)

    def test_budget_feasibility(self):
        f = np.array([.2, .5, 2., 5.])
        g = e_gamma_at_budget(f, .75)
        self.assertAlmostEqual(np.maximum(1 - g / f, 0).mean(), .75, places=8)
        self.assertIsNone(e_gamma_at_budget(f, .01))

    def test_iid_mixture_pilots(self):
        rng = np.random.default_rng(81)
        counts = np.array([gaussian(rng, 200, .2, 3.5, 1, .6, iid=True)[0].sum() for _ in range(1000)])
        self.assertAlmostEqual(counts.mean(), 40, delta=1)
        self.assertAlmostEqual(counts.var(), 32, delta=4)

    def test_population_budget_formulas(self):
        rng = np.random.default_rng(61)
        _, _, q, _, f, _, _ = gaussian(rng, 500000, .2, 3.5, -1, .6)
        self.assertAlmostEqual(gaussian_e_budget(.5, .2, 3.5, -1), np.maximum(1 - .5 / f, 0).mean(), delta=.002)
        self.assertAlmostEqual(gaussian_p_budget(.5, .2, 3.5, -1), (1 - .5 * q).mean(), delta=.002)
        g = population_e_gamma(.8, .2, 3.5, -1)
        self.assertAlmostEqual(gaussian_e_budget(g, .2, 3.5, -1), .8, places=8)
        qt = rng.random(1000) ** 2
        evalq = rng.random(500000) ** 2
        for method in ('known', 'parametric', 'histogram'):
            f, lower = (.5 / np.sqrt(evalq), .5) if method == 'known' else fit_density(qt, evalq, method)
            self.assertAlmostEqual(beta_density_budget(qt, method, 0, .2, 1), np.mean(1 - lower / f), delta=.002)

    def test_density_is_normalized(self):
        rng = np.random.default_rng(91)
        train = rng.random(1000) ** 2
        grid = (np.arange(20000) + .5) / 20000
        f, lower = fit_density(train, grid, 'histogram')
        self.assertAlmostEqual(f.mean(), 1, places=10)
        self.assertGreater(lower, 0)
        f, lower = fit_density(train, grid, 'parametric')
        self.assertAlmostEqual(lower, .5, delta=.05)

    def test_joint_oracle_and_fit(self):
        rng = np.random.default_rng(15)
        x = rng.standard_normal(100000) + .3
        z = .6 * (x - .3) + .8 * rng.standard_normal(len(x))
        intercept, slope, sd = fit_conditional(x, z)
        self.assertAlmostEqual(intercept, -.18, delta=.01)
        self.assertAlmostEqual(slope, .6, delta=.01)
        self.assertAlmostEqual(sd, .8, delta=.01)
        p = ndtr(-(.6 * (x - .3) + .8 * rng.standard_normal(len(x))))
        self.assertAlmostEqual(np.mean(p <= .05), .05, delta=.003)

    def test_proximal_null_and_confounding(self):
        rng = np.random.default_rng(18)
        _, p, q, _, extra = proximal_statistics(rng, 3000, 1000, 0, 1.5)
        self.assertLess(abs(extra['proximal_null_mean_estimate']), .02)
        self.assertAlmostEqual(np.mean(p <= .05), .05, delta=.015)
        self.assertGreater(np.mean(q <= .05), .5)

    def test_iv_matches_two_stage_and_sandwich(self):
        rng = np.random.default_rng(39)
        n = 800
        u = rng.standard_normal(n)
        a = u + rng.standard_normal(n)
        z = u + .5 * rng.standard_normal(n)
        w = u + .5 * rng.standard_normal(n)
        y = .4 * a + u + rng.standard_normal(n)
        h = np.column_stack([np.ones(n), a, z])
        x = np.column_stack([np.ones(n), a, w])
        inv = np.linalg.inv(h.T @ x)
        coef = inv @ h.T @ y
        first = np.linalg.lstsq(h, w, rcond=None)[0]
        s = h @ first
        d = np.column_stack([np.ones(n), a, s])
        two_stage = np.linalg.lstsq(d, y, rcond=None)[0]
        np.testing.assert_allclose(coef, two_stage, atol=1e-10)
        # Stacked six-dimensional estimating-equation sandwich, including stage 1.
        r1 = w - s
        r2 = y - d @ coef
        jac = np.zeros((6, 6))
        jac[:3, :3] = -(h.T @ h) / n
        jac[3:, 3:] = -(d.T @ d) / n
        jac[3:, :3] = -coef[2] * (d.T @ h) / n
        jac[5, :3] += (h.T @ r2) / n
        score = np.column_stack([h * r1[:, None], d * r2[:, None]])
        ji = np.linalg.inv(jac)
        cov = ji @ (score.T @ score / n) @ ji.T / n
        ivcov = inv @ (h.T @ ((y - x @ coef)[:, None] ** 2 * h)) @ inv.T
        self.assertAlmostEqual(cov[4, 4], ivcov[1, 1], places=10)

    def test_revised_gaussian_model(self):
        rng = np.random.default_rng(71)
        _, _, _, _, _, x, z = gaussian(rng, 150000, 0, 3.5, 1, .5)
        self.assertAlmostEqual(x.mean(), 0, delta=.02)
        self.assertAlmostEqual(x.std(), 1.5, delta=.02)
        self.assertAlmostEqual(z.std(), 1, delta=.02)
        self.assertAlmostEqual(np.corrcoef(x,z)[0,1], .5, delta=.01)

    def test_beta_joint_oracle(self):
        from run import beta_family
        from scipy.special import ndtri
        rng = np.random.default_rng(72)
        for shape in (.5, .2):
            _, p, q = beta_family(rng, 150000, 0, .2, .5, null_shape=shape)
            x = ndtri(np.clip(q**shape, 1e-15, 1-1e-15))
            reconstructed = ndtr(.5*x + np.sqrt(.75)*rng.standard_normal(len(x)))
            self.assertAlmostEqual(np.mean(reconstructed<=.05), .05, delta=.003)
            self.assertAlmostEqual(np.corrcoef(x,ndtri(p))[0,1], .5, delta=.01)

    def test_loo_budget_matches_explicit_exclusion(self):
        from run import loo_e_gamma_at_budget
        f = np.array([0., .001, .04, .2, .8, 2., 20., 1000.])
        for budget in (.4, .75):
            gamma, feasible = loo_e_gamma_at_budget(f, budget)
            for i in range(len(f)):
                others = np.delete(f, i)
                expected = e_gamma_at_budget(others[others>0], budget*len(others)/(others>0).sum())
                if expected is None:
                    self.assertFalse(feasible[i])
                    self.assertEqual(gamma[i], 1.)
                else:
                    self.assertTrue(feasible[i])
                    self.assertAlmostEqual(gamma[i], expected, delta=2e-9)
                changed = f.copy(); changed[i] = 1e6
                other_gamma, _ = loo_e_gamma_at_budget(changed, budget)
                self.assertAlmostEqual(gamma[i], other_gamma[i], delta=2e-9)
        with self.assertRaises(ValueError):
            loo_e_gamma_at_budget([1.], .75)

    def test_active_e_with_index_specific_gamma(self):
        f = np.array([0., .2, 2., 20.]); e = np.array([1., 2., 3., 4.])
        gamma = np.array([.1, .2, .5, .9]); u = np.array([.4, .4, .4, .4])
        values, mask, _ = active_e(f, e, gamma, u)
        for i in range(len(f)):
            v,m,_ = active_e(f[i:i+1], e[i:i+1], gamma[i], u[i:i+1])
            self.assertEqual(mask[i], m[0]); self.assertEqual(values[i], v[0])

    def test_budget_curve_targets_are_attainable(self):
        from run import tuning_budget_targets
        for pi in (.05,.2):
            for quality in (-1,0,1):
                targets=tuning_budget_targets(pi,3.5,quality)
                self.assertTrue({.4,.75,.97}.issubset(targets))
                for budget in targets:
                    g=population_e_gamma(budget,pi,3.5,quality)
                    self.assertIsNotNone(g)
                    self.assertGreater(g,0); self.assertLessEqual(g,1)
                    self.assertAlmostEqual(gaussian_e_budget(g,pi,3.5,quality),budget,delta=2e-8)


if __name__ == '__main__':
    unittest.main()
