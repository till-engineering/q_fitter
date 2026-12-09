"""Fit of the Weibull parameters k (shape), λ (scale) to the measured crack curves (FIT.md).

    contribution of a pore part = w · W(σ),   W(σ) = (1 - exp(-(σ/λ)^k)) / (1 - exp(-(1/λ)^k))

Model curve: share of Σ w W(σ) of the pores at a stress <= σ, counting only parts in [sigma_min,
sigma_top]; fit.weight = none: all pores of all IDs pooled, cracks: the curve of every ID weighted by
the number of its cracks (pool.py). Target (config.yaml fit.target): the curves
of fit.curves, or the crack origins of the input directly. Fitted per curve: the (k, λ) with the
smallest RMS distance between model and curve on fit.points evenly spaced stresses. A parameter with
config.yaml weibull.<name>.fixed is held at that value; with both fixed nothing is fitted (the RMS at
the fixed point is shown).

Compared is only the range in which the stress field exists: up to sigma_top = min(sigma_max, highest
stress of the fields of the sections); both curves are taken conditional on [sigma_min, sigma_top].

Search (the same for the window, the stability and the influence analysis – Fitter.fit_selection):
  1. scan: fit.scan points per free parameter over its range (log10 for a logarithmic one), every
     combination
  2. refinement from the best scan point: Nelder-Mead (scipy) in coordinates where every free
     parameter runs from 0 to 1 over its range, bounded to the range, restarted until it no longer
     improves (a simplex follows the long, slanted valley that k and λ form together, which a search
     along the axes only crawls along)
Started from a known result (start=...), step 1 is skipped: used for the influence of single pores,
where leaving one pore out moves the minimum only a little.
"""

import math
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from .config import CRACKS, FORMULA, PARAMETERS, Parameter
from .curves import Curve, crack_curve, load_curves
from .data import Sample
from .pool import Pool, Selection, crack_stresses

FIELD_SAMPLES = 401         # per axis: highest stress of a field (formula) on this mesh over the frame
TOLERANCE = 1e-6            # refinement: parameter accuracy as share of the range (also: at the edge)
RESTARTS = 5                # refinement: Nelder-Mead runs at most (each from the result of the last)
UNDETERMINED_RMS = 1e-4     # a parameter that reaches an end of its range with the RMS rising by less
                            # (0.01 percentage points) is reported as not determined by the data


@dataclass
class Result:
    curve: Curve
    k: float                    # nan: no fit (no data)
    lam: float                  # λ (parameter name 'lambda', a Python keyword)
    rms: float                  # RMS distance (share 0..1)
    at_limit: tuple[str, ...] = ()      # free parameters at the edge of their range
    undetermined: tuple[str, ...] = ()  # free parameters that can go to an end of their range at about
                                        # the same RMS (e.g. λ for W = σ^k): their value means nothing

    def value(self, name: str) -> float:
        return self.lam if name == "lambda" else getattr(self, name)


@dataclass
class Scan:
    """RMS of the scan of all data, for the fit panel: rms (curves, *len(axes)) over the free parameters."""
    names: tuple[str, ...]
    axes: tuple[np.ndarray, ...]
    rms: np.ndarray


@dataclass
class Fit:
    method: str
    results: list[Result]
    scan: Scan | None = None
    note: str = ""              # why there is no fit

    @property
    def ok(self) -> bool:
        return not self.note


class Fitter:
    def __init__(self, samples: list[Sample], config: dict):
        fit = config["fit"]
        self.samples, self.target, self.weight = samples, fit["target"], fit["weight"]
        self.parameters: dict[str, Parameter] = config["parameters"]
        self.free = [p for p in self.parameters.values() if p.free]
        self.scan_points = int(fit["scan"])
        self.sigma_min, self.sigma_max = float(fit["sigma_min"]), float(fit["sigma_max"])
        self.field_max = field_max(samples)
        self.sigma_top = min(self.sigma_max, self.field_max) if math.isfinite(self.field_max) else self.sigma_max
        if self.sigma_top <= self.sigma_min:
            raise ValueError(f"the stress fields reach only σ = {self.field_max:.3g}, not above "
                             f"config.yaml fit.sigma_min = {self.sigma_min:g}")
        self.grid = np.linspace(self.sigma_min, self.sigma_top, int(fit["points"]))
        cracks = [crack_stresses(s, self.sigma_min, self.sigma_top) for s in samples]
        self.crack_sigma = np.concatenate(cracks) if cracks else np.empty(0)     # the cracks in the range
        self.crack_total = sum(len(s.cracks) for s in samples)                   # all cracks with a position
        self.formula_curves = load_curves(fit.get("curves"), self.grid) if self.target == FORMULA else []
        self._pools: dict[str, Pool] = {}
        self._fits: dict[str, Fit] = {}

    @property
    def curves(self) -> list[Curve]:
        """The curves of all data (names for the window, number of results)."""
        if self.target == FORMULA:
            return self.formula_curves
        curve = crack_curve(self.crack_sigma, self.grid)       # the cracks do not depend on the pore stress
        return [curve] if curve else []

    def pool(self, method: str) -> Pool:
        if method not in self._pools:
            self._pools[method] = Pool(self.samples, method, self.grid)
        return self._pools[method]

    def model(self, method: str, k: float, lam: float) -> np.ndarray:
        """F on the grid for all data at (k, λ)."""
        pool = self.pool(method)
        return pool.curves(pool.prepare(pool.everything(), self.weight), k, lam)[0]

    # ---------------------------------------------------------------- fit

    def cached(self, method: str) -> bool:
        return method in self._fits

    def fit(self, method: str) -> Fit:
        """The fit of all data (cached per pore stress method)."""
        if method not in self._fits:
            pool = self.pool(method)
            note = self.problem(pool)
            if note:
                self._fits[method] = Fit(method, [], note=note)
            else:
                results, scan = self.fit_selection(pool, pool.everything(), keep_scan=True)
                self._fits[method] = Fit(method, results, scan)
        return self._fits[method]

    def problem(self, pool: Pool) -> str:
        """Why there is nothing to fit with all data, or ''."""
        where = f"[{self.sigma_min:g}, {self.sigma_top:.3g}]"
        if self.target == FORMULA and not self.formula_curves:
            return "no curves in config.yaml fit.curves"
        if self.target == CRACKS and pool.target(pool.everything()) is None:
            return f"no crack origins in input with σ in {where}"
        if not pool.has_pores():
            return f"no pores with σ in {where}"
        return ""

    def fit_selection(self, pool: Pool, selection: Selection, start: list[Result] | None = None,
                      keep_scan: bool = False) -> tuple[list[Result], Scan | None]:
        """The fit of the selected data: one Result per curve (nan where nothing can be fitted)."""
        if self.target == FORMULA:
            curves = self.formula_curves
        else:
            crack = pool.target(selection)
            curves = [crack] if crack else []
        prepared = pool.prepare(selection, self.weight)
        if not curves or prepared is None:
            empty = curves or [Curve("no cracks", np.full(len(self.grid), np.nan), CRACKS)]
            return [Result(c, math.nan, math.nan, math.nan) for c in empty], None
        targets = np.array([c.values for c in curves])

        def rms(units: np.ndarray) -> np.ndarray:
            """RMS (curves, points) at the points (points, free parameters) in units."""
            k, lam = self._values(units)
            model = pool.curves(prepared, k, lam)
            return np.sqrt(np.mean((model[None, :, :] - targets[:, None, :]) ** 2, axis=2))

        lo = np.array([p.to_unit(p.min) for p in self.free])
        hi = np.array([p.to_unit(p.max) for p in self.free])
        scan = None
        if start is not None and (len(start) != len(curves)
                                  or not all(np.isfinite([r.value(p.name) for r in start for p in self.free]))):
            start = None                                    # no usable start: scan as for all data
        if not self.free:
            starts = np.zeros((len(curves), 0))
        elif start is None:
            axes = [np.linspace(a, b, self.scan_points) for a, b in zip(lo, hi)]
            points = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, len(axes))
            values = rms(points)                                            # (curves, points)
            starts = points[np.nanargmin(values, axis=1)]
            if keep_scan:
                scan = Scan(tuple(p.name for p in self.free),
                            tuple(np.array([p.from_unit(u) for u in a]) for p, a in zip(self.free, axes)),
                            values.reshape(len(curves), *[len(a) for a in axes]))
        else:
            starts = np.array([[p.to_unit(r.value(p.name)) for p in self.free] for r in start])

        results = []
        for i, curve in enumerate(curves):
            if self.free:
                best, value = _refine(lambda u: rms(u)[i], starts[i], lo, hi, 1 / (self.scan_points - 1))
            else:
                best, value = starts[i], float(rms(starts[i][None, :])[i, 0])
            k, lam = self._values(best[None, :])
            limit = tuple(p.name for p, u, a, b in zip(self.free, best, lo, hi)
                          if min(u - a, b - u) < TOLERANCE * (b - a))
            results.append(Result(curve, float(k[0]), float(lam[0]), float(value), limit,
                                  _undetermined(lambda u: rms(u)[i], best, value, self.free, lo, hi)))
        return results, scan

    def tables(self, fit: Fit, sliders: tuple[float, float] | None = None) -> dict[str, pd.DataFrame]:
        """The two compared distributions as tables (for Excel), sheet name -> table:
        Curves  on the comparison grid: σ, every measured curve, the model at its fitted k, λ (and at the
                sliders), cumulated share in %
        Cracks  every crack origin with a position: ID, crack, ξ, ζ, σ, used in the fit (σ in the range),
                the measured step (share of the used cracks with σ <= its σ, %) and the model there
        Fit     k, λ, RMS and the notes per curve, with the settings of the comparison"""
        method, grid = fit.method, self.grid
        models = [(r, self.model(method, r.k, r.lam)) for r in fit.results if np.isfinite(r.k)]
        curves = pd.DataFrame({"sigma": grid})
        for result in fit.results:
            curves[f"{result.curve.name}: measured (%)"] = result.curve.values * 100
        for result, model in models:
            curves[f"{result.curve.name}: model k = {result.k:.4g}, λ = {result.lam:.4g} (%)"] = model * 100
        if sliders is not None:
            curves[f"model sliders k = {sliders[0]:.4g}, λ = {sliders[1]:.4g} (%)"] = (
                self.model(method, *sliders) * 100)

        rows = []
        for sample in self.samples:
            if sample.stress is None or not sample.cracks:
                continue
            sigma = np.atleast_1d(np.asarray(sample.stress.evaluate(
                [c.xi for c in sample.cracks], [c.zeta for c in sample.cracks]), dtype=np.float64))
            rows += [{"ID": sample.id, "crack": c.label, "image": c.image, "xi": c.xi, "zeta": c.zeta, "sigma": s,
                      "used": bool(self.sigma_min <= s <= self.sigma_top)} for c, s in zip(sample.cracks, sigma)]
        cracks = pd.DataFrame(rows, columns=["ID", "crack", "image", "xi", "zeta", "sigma", "used"])
        cracks = cracks.sort_values("sigma", kind="stable").reset_index(drop=True)
        used = cracks["used"].to_numpy(dtype=bool)
        step = np.full(len(cracks), np.nan)
        step[used] = np.arange(1, used.sum() + 1) / max(used.sum(), 1) * 100
        cracks["measured cumulated (%)"] = step
        for result, model in models:
            values = np.interp(cracks["sigma"], grid, model) * 100
            cracks[f"model k = {result.k:.4g}, λ = {result.lam:.4g} (%)"] = np.where(used, values, np.nan)

        summary = pd.DataFrame([{
            "curve": r.curve.name, "k": r.k, "lambda": r.lam, "RMS (%)": r.rms * 100,
            "at the edge of its range": ", ".join(r.at_limit), "not determined by the data": ", ".join(r.undetermined),
            "pore stress": method, "weight": self.weight, "target": self.target,
            "sigma_min": self.sigma_min, "sigma_top": self.sigma_top, "cracks used": int(used.sum()),
            "cracks with a position": len(cracks)} for r in fit.results])
        return {"Curves": curves, "Cracks": cracks, "Fit": summary}

    def _values(self, units: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Points in units of the free parameters (points, free) -> k, λ arrays (fixed ones filled in)."""
        columns = {p.name: np.array([p.from_unit(u) for u in units[:, k]]) for k, p in enumerate(self.free)}
        values = [columns.get(name, np.full(len(units), self.parameters[name].fixed)) for name in PARAMETERS]
        return values[0], values[1]


def write_tables(path, tables: dict[str, pd.DataFrame], writer: pd.ExcelWriter | None = None) -> None:
    """The sheets of Fitter.tables to an Excel file (or into an open writer, as further sheets)."""
    if writer is None:
        with pd.ExcelWriter(path, engine="openpyxl") as new:
            write_tables(path, tables, new)
        return
    for name, table in tables.items():
        table.to_excel(writer, sheet_name=name, index=False)


def _refine(function, start: np.ndarray, lo: np.ndarray, hi: np.ndarray, size: float):
    """Minimum of function (points in units -> values) from start: Nelder-Mead in coordinates t = 0..1
    over the range of every parameter, every simplex `size` wide (one scan step) around the current
    point, restarted from its result while that still improves (a fresh simplex does not stop early
    in a narrow valley). -> (point in units, value)."""
    span = hi - lo

    def scaled(t: np.ndarray) -> float:
        return float(function((lo + np.clip(t, 0, 1) * span)[None, :])[0])

    t = (np.asarray(start, dtype=np.float64) - lo) / span
    value = scaled(t)
    for _ in range(RESTARTS):
        # first simplex: the point and one step along every axis (inwards at the edge of the range)
        simplex = np.vstack([t] + [np.clip(t + size * np.eye(len(t))[k] * (1 if t[k] < 0.5 else -1), 0, 1)
                                   for k in range(len(t))])
        result = minimize(scaled, t, method="Nelder-Mead", bounds=[(0, 1)] * len(t),
                          options={"initial_simplex": simplex, "xatol": TOLERANCE, "fatol": 1e-14,
                                   "maxiter": 2000, "adaptive": len(t) > 1})
        if not result.fun < value - 1e-14:
            break
        t, value = np.clip(result.x, 0, 1), float(result.fun)
    return lo + t * span, value


def _undetermined(function, best: np.ndarray, value: float, free: list[Parameter], lo: np.ndarray,
                  hi: np.ndarray) -> tuple[str, ...]:
    """Free parameters that can be moved to an end of their range (the others kept) with the RMS
    rising by less than UNDETERMINED_RMS: the data does not fix them there."""
    names = []
    for k, parameter in enumerate(free):
        # only the ends away from the best point (a minimum at the edge is "at the limit", not flat)
        far = [end for end in (lo[k], hi[k]) if abs(end - best[k]) > TOLERANCE * 10 * (hi[k] - lo[k])]
        if not far:
            continue
        ends = np.repeat(best[None, :], len(far), axis=0)
        ends[:, k] = far
        if np.nanmin(function(ends)) - value < UNDETERMINED_RMS:
            names.append(parameter.name)
    return tuple(names)


def field_max(samples: list[Sample]) -> float:
    """The highest stress of the stress field of the project over the sample frame (xi and zeta
    0..1); nan without samples."""
    fields = {sample.stress.key: sample.stress for sample in samples if sample.stress is not None}
    tops = []
    axis = np.linspace(0.0, 1.0, FIELD_SAMPLES)
    for field in fields.values():
        xs, zs = axis, axis
        if field.grid_xi is not None:                   # the maximum of a bilinear grid lies on a node
            xs = np.union1d(axis, np.clip(field.grid_xi, 0, 1))
            zs = np.union1d(axis, np.clip(field.grid_zeta, 0, 1))
        xi, zeta = np.meshgrid(xs, zs)
        tops.append(float(np.nanmax(field.evaluate(xi, zeta))))
    return min(tops) if tops else math.nan
