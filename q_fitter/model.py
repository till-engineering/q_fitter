"""The model: how strongly a pore part at the relative stress σ counts (FIT.md).

    W(σ) = (1 - exp(-(σ/m)^n)) / (1 - exp(-(1/m)^n))          contribution of a part = w · W(σ)

σ is the relative stress of the stress field (1 = full stress). W is the Weibull distribution
function, scaled to W(1) = 1; W(0) = 0 and W rises with σ. n is the shape, m the scale: for
m >> 1 W is the power law σ^n, for small m W saturates (all highly loaded parts count about the
same).

The numerics stay exact at the extremes: log(1 - exp(-x)) is evaluated as log(x) for tiny x (large m:
1 - exp(-x) would lose all digits) and as 0 for huge x (small m), so W never becomes 0/0.
"""

import numpy as np

TINY_LOG_X = -20.0          # below: log(1 - exp(-x)) = log(x) to 1e-9 (x < 2e-9)


def _log_cdf(log_x):
    """log(1 - exp(-x)) for x = exp(log_x), stable for every log_x (also -inf -> -inf)."""
    x = np.exp(np.minimum(log_x, 700.0))
    return np.where(log_x < TINY_LOG_X, log_x, np.log(-np.expm1(-x)))


def log_weibull(sigma, n, m) -> np.ndarray:
    """log W(σ) (σ <= 0: -inf). Used where only ratios of W count (model curves, shares): there W
    itself can underflow to 0 for large n or σ far below 1, its logarithm cannot."""
    sigma = np.asarray(sigma, dtype=np.float64)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        log_ratio = np.log(np.maximum(sigma, 0.0) / m)               # -inf at σ = 0
        return _log_cdf(n * log_ratio) - _log_cdf(n * np.log(1.0 / np.asarray(m, dtype=np.float64)))


def weibull(sigma, n, m) -> np.ndarray:
    """W(σ) for σ (array) and n, m (numbers or arrays broadcasting with σ); σ <= 0 gives 0."""
    return np.exp(log_weibull(sigma, n, m))
