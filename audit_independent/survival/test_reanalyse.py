"""Hand-checkable examples and regression tests for the independent C2 audit."""
import numpy as np
import pandas as pd
from scipy import optimize

import reanalyse as audit


def test_efron_ties_against_scalar_likelihood():
    # x=0 and x=1 each occur in three patients, one of each dies at t=1.
    d = pd.DataFrame({"os_months": [1, 1, 2, 3, 4, 5],
                      "os_event": [1, 1, 1, 1, 0, 0], "x": [1, 0, 1, 0, 0, 1]})
    fit = audit.cox(d, ["x"])

    def objective(b):
        r = np.exp(b)
        return np.log((3 + 3*r) * (2.5 + 2.5*r) * (2 + 2*r) * (2 + r)) - 2*b

    b = optimize.minimize_scalar(objective).x
    np.testing.assert_allclose(fit.beta, [b], atol=1e-6)
    h = 1e-4
    observed_info = (objective(b+h) - 2*objective(b) + objective(b-h)) / h**2
    np.testing.assert_allclose(fit.se, [observed_info**-0.5], atol=1e-6)
    np.testing.assert_allclose(fit.survival(d, 1.0)[0], np.exp(-2*np.exp(b)/(3+3*np.exp(b))),
                               atol=1e-6)


def test_patient_resampling_and_risk_ties():
    t, e = np.array([1, 2, 3]), np.array([1, 1, 0])
    w = np.array([[1., 1., 1.], [2., 1., 1.]])
    lp = np.array([3., 3., 2.])
    np.testing.assert_allclose(audit.harrell(t, e, w, lp), [2.5/3, 4/5])
    s, before = audit.km(t, e, w, 2.5)
    np.testing.assert_allclose(s, [1/3, 1/4])
    np.testing.assert_allclose(before[0], [1, 2/3, 1/3])


def test_ipcw_known_censoring():
    # Patient 2 is censored. At t=2.5 the two later observations get weights 3/2.
    t, e = np.array([1, 2, 3, 4]), np.array([1, 0, 1, 0])
    values = audit.brier(t, e, np.ones((1, 4)), np.array([0.1, 0.2, 0.3, 0.4]), 2.5)
    np.testing.assert_allclose(values, [(0.1**2 + 1.5*(0.7**2 + 0.6**2))/4])


def test_bh_monotonicity_step():
    np.testing.assert_allclose(audit.bh([0.01, 0.015, 0.03, 0.8]), [0.03, 0.03, 0.04, 0.8])


def test_c2_snapshot_regression():
    frames = audit.load_data()
    coef, lr, cohorts = audit.analyse(frames)
    assert cohorts.n.sum() == 889
    assert cohorts.deaths.sum() == 485
    audit.check_reference(coef, lr)
    np.testing.assert_allclose(audit.meta(coef).hr, [1.233081, 1.277408, 1.237001], atol=1e-6)
    n = sum(len(frames[c]) for c in (audit.PAAD, audit.EXT))
    assert n == 304
