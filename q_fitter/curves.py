"""The measured curves the model is fitted to (FIT.md): cumulated share of the crack origins over the
relative stress σ, from 0 at sigma_min to 1 at sigma_top, on the comparison grid.

    formula   a curve of config.yaml fit.curves, e.g. the cubic trend line from Excel
    cracks    the crack origins of the input: share of the cracks with σ <= grid point
"""

import re
from dataclasses import dataclass

import numpy as np

from .config import CRACKS, FORMULA
from .stress import FORMULA_NAMES


@dataclass
class Curve:
    name: str
    values: np.ndarray          # target share 0..1 on the grid
    kind: str = FORMULA         # FORMULA (fit.curves) | CRACKS (crack origins of the input)
    formula: str = ""           # as in config.yaml
    warning: str = ""           # e.g. not rising everywhere


def parse_formula(text: str) -> str:
    """Formula as written by hand or copied from an Excel trend line -> NumPy expression in sigma.
    Allowed besides NumPy: 'x' or 'sigma' for σ, '^' / '²' / '³' for powers, 'x3' for x^3 (Excel loses
    the superscript when copied), '3x' for 3*x, a decimal comma between digits ('1,5' = 1.5; separate
    function arguments with ', ') and a leading 'y ='."""
    s = str(text).strip()
    s = re.sub(r"^\s*[yY]\s*=", "", s)
    s = s.replace("−", "-").replace("²", "^2").replace("³", "^3").replace("^", "**")
    s = re.sub(r"(?<=\d),(?=\d)", ".", s)
    s = re.sub(r"(?<![A-Za-z_])x(\d)", r"x**\1", s)                     # x3 -> x**3
    s = re.sub(r"(\d)\s*(?=(x|sigma)(?![A-Za-z_]))", r"\1*", s)         # 3x -> 3*x
    return re.sub(r"\bx\b", "sigma", s)


def load_curves(entries: list | None, grid: np.ndarray) -> list[Curve]:
    """The curves of config.yaml fit.curves on the grid [sigma_min, sigma_top], scaled to 0 at the
    first and 1 at the last grid point (percent or share and small offsets of a trend line at the
    ends do not matter)."""
    curves = []
    for k, entry in enumerate(entries or []):
        name = str(entry.get("name", f"curve {k + 1}"))
        formula = str(entry["formula"])
        expression = parse_formula(formula)
        try:
            raw = eval(expression, {"__builtins__": {}}, {**FORMULA_NAMES, "sigma": grid})
        except Exception as error:
            raise ValueError(f"config.yaml fit.curves '{name}': formula '{formula}' cannot be evaluated "
                             f"(read as '{expression}'): {type(error).__name__}: {error}") from error
        raw = np.broadcast_to(np.asarray(raw, dtype=np.float64), grid.shape).copy()
        if not np.all(np.isfinite(raw)):
            raise ValueError(f"config.yaml fit.curves '{name}': formula is not finite on [{grid[0]}, {grid[-1]}]")
        span = raw[-1] - raw[0]
        if span <= 0:
            raise ValueError(f"config.yaml fit.curves '{name}': value at σ = {grid[-1]:.3g} not above "
                             f"the value at sigma_min")
        values = (raw - raw[0]) / span
        warning = "curve falls in places (cumulated frequency must rise)" if np.any(np.diff(values) < -1e-6) else ""
        curves.append(Curve(name, values, FORMULA, formula, warning))
    names = [c.name for c in curves]
    twice = sorted({name for name in names if names.count(name) > 1})
    if twice:                                           # results and tables are matched by the name
        raise ValueError(f"config.yaml fit.curves: name used more than once: {', '.join(twice)}")
    return curves


def crack_curve(sigma: np.ndarray, grid: np.ndarray, counts: np.ndarray | None = None) -> Curve | None:
    """The crack origins as target: (counted) share of the cracks with σ <= grid point. counts: how
    often every crack counts (a draw of the stability analysis); None = once. No cracks: None."""
    counts = np.ones(len(sigma)) if counts is None else np.asarray(counts, dtype=np.float64)
    total = counts.sum()
    if not len(sigma) or total <= 0:
        return None
    order = np.argsort(sigma, kind="stable")
    cumulative = np.concatenate([[0.0], np.cumsum(counts[order])])
    values = cumulative[np.searchsorted(sigma[order], grid, side="right")] / total
    return Curve(f"cracks in input (n = {total:g})", values, CRACKS)
