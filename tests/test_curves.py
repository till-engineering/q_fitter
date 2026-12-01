import numpy as np
import pytest

from q_fitter.curves import crack_curve, load_curves, parse_formula


@pytest.mark.parametrize("text, expected", [
    ("y = -1600x^3 + 3600x^2 - 2400x + 500", "-1600*sigma**3 + 3600*sigma**2 - 2400*sigma + 500"),
    ("y = -1600x3 + 3600x2", "-1600*sigma**3 + 3600*sigma**2"),
    ("1,5x²", "1.5*sigma**2"),
    ("exp(sigma) - 1", "exp(sigma) - 1"),
])
def test_parse_formula(text, expected):
    assert parse_formula(text).replace(" ", "") == expected.replace(" ", "")


def test_curve_scaled_to_range():
    grid = np.linspace(0.5, 0.98, 49)
    (curve,) = load_curves([{"name": "c", "formula": "y = -1600x^3 + 3600x^2 - 2400x + 500"}], grid)
    assert curve.values[0] == 0 and curve.values[-1] == pytest.approx(1)
    assert not curve.warning


def test_falling_curve_warns():
    (curve,) = load_curves([{"name": "c", "formula": "x + 0.3*sin(40*x)"}], np.linspace(0.5, 1, 101))
    assert curve.warning


def test_crack_curve_counts():
    grid = np.linspace(0.5, 1, 6)
    sigma = np.array([0.55, 0.75, 0.95])
    assert np.allclose(crack_curve(sigma, grid).values, [0, 1 / 3, 1 / 3, 2 / 3, 2 / 3, 1])
    twice_first = crack_curve(sigma, grid, np.array([2, 1, 1])).values
    assert np.allclose(twice_first, [0, 0.5, 0.5, 0.75, 0.75, 1])
    assert crack_curve(np.empty(0), grid) is None
