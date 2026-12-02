import numpy as np
import pytest

from q_fitter.model import weibull

SIGMA = np.linspace(0, 1.2, 241)


@pytest.mark.parametrize("k, lam", [(1, 0.1), (10, 1), (50, 10), (0.5, 0.05), (60, 20), (3, 1e5)])
def test_ends_monotone_finite(k, lam):
    w = weibull(SIGMA, k, lam)
    assert np.all(np.isfinite(w))
    assert w[0] == 0
    assert weibull(1.0, k, lam) == pytest.approx(1.0, rel=1e-12)
    assert np.all(np.diff(w) >= -1e-15)


def test_large_lambda_is_power_law():
    for k in (1, 8, 40):
        assert np.allclose(weibull(SIGMA[1:], k, 1e6), SIGMA[1:] ** k, rtol=1e-6)


def test_small_lambda_saturates():
    w = weibull(np.array([0.5, 0.8, 1.0]), 5, 0.1)
    assert np.allclose(w, 1.0)


def test_formula():
    sigma, k, lam = np.array([0.6, 0.9]), 4.0, 0.7
    expected = (1 - np.exp(-(sigma / lam) ** k)) / (1 - np.exp(-(1 / lam) ** k))
    assert np.allclose(weibull(sigma, k, lam), expected, rtol=1e-12)


def test_negative_stress_counts_nothing():
    assert weibull(np.array([-0.5]), 2.5, 1.0)[0] == 0


def test_broadcast():
    w = weibull(SIGMA[None, :], np.array([[2.0], [5.0]]), np.array([[0.5], [3.0]]))
    assert w.shape == (2, len(SIGMA))
    assert np.allclose(w[1], weibull(SIGMA, 5.0, 3.0))
