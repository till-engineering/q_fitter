"""Stability of the fitted q (stability_main.py, settings: stability.yaml).

The samples are drawn again at random many times and q is fitted for every draw:

    bootstrap   as many units as there are, with replacement -> spread of q = uncertainty of the q
                of all data; confidence interval = percentiles of the q of the runs
    exclude     a random share of the units is left out (keep_fraction is kept), q is fitted to the
                rest -> how much q depends on which samples are in

    unit id            whole IDs with all their sections
         image         single sections of all IDs together, grouped by their ID again
         hierarchical  IDs with replacement, then the sections of every drawn ID with replacement
                       (only bootstrap)

Target (config.yaml fit.target): formula -> the curves of fit.curves, the same for every draw;
cracks -> the crack origins of the IDs in the draw only (an ID left out takes its cracks with it, an
ID drawn twice counts its cracks twice); with unit image an ID stays in as long as one of its
sections is in.

Fast: F_q of every section is computed once for all q of the scan (config.yaml q) on the grid of
the fit (cumulated Σ w g^q up to every grid point, all scaled by g_top^q). A draw is then only a
sum over these tables:

    weight id    every drawn copy of an ID: F = Σ_its sections C / Σ_its sections C(g_top);
                 model = mean over the copies
    weight pore  F = Σ_all drawn sections C / Σ C(g_top)

The same g range (g_min, g_top of ALL data) is used for every draw. q of a draw = minimum of the
RMS on the q scan, refined by a parabola through the minimum and its two neighbours (the fit in the
window refines by golden section: both are printed for all data).
"""

import math
from dataclasses import dataclass

import numpy as np
import pandas as pd
import yaml

from .data import METHODS, PROJECT_DIR, RUN, Sample
from .fit import CRACKS, Fitter, crack_curve, crack_stresses

CONFIG = PROJECT_DIR / "stability.yaml"
MODES = ("bootstrap", "exclude")
UNITS = ("id", "image", "hierarchical")


def load_settings() -> dict:
    with open(CONFIG, encoding="utf-8") as file:
        settings = yaml.safe_load(file)
    checks = (("pore_stress", (RUN, *METHODS)), ("mode", MODES), ("unit", UNITS))
    for key, allowed in checks:
        if settings[key] not in allowed:
            raise ValueError(f"stability.yaml {key}: '{settings[key]}' – allowed: {', '.join(allowed)}")
    if settings["mode"] == "exclude" and settings["unit"] == "hierarchical":
        raise ValueError("stability.yaml: unit hierarchical only with mode bootstrap")
    if not 0 < float(settings["keep_fraction"]) < 1:
        raise ValueError("stability.yaml keep_fraction: 0 < fraction < 1 needed")
    if not 0 < float(settings["confidence"]) < 100:
        raise ValueError("stability.yaml confidence: 0 < confidence < 100 needed")
    if int(settings["runs"]) < 1:
        raise ValueError("stability.yaml runs: at least 1")
    return settings


@dataclass
class Section:
    id: str
    image: str


class Tables:
    """Cumulated Σ w g^q of every section with pores in [g_min, g_top]: cum (sections, q, grid);
    the crack stresses of every ID."""

    def __init__(self, fitter: Fitter, samples: list[Sample], method: str, report=print):
        grid, q_scan = fitter.grid, fitter.q_scan
        log_top = math.log(fitter.g_top)
        self.sections: list[Section] = []
        self.left_out: list[str] = []
        self.cracks: dict[str, np.ndarray] = {}
        tables = []
        for sample in samples:
            for image in sample.images:
                if not image.ok:
                    continue
                _, w, g = image.parts[image.method(method)]
                keep = (g >= fitter.g_min) & (g <= fitter.g_top) & (w > 0)
                if not keep.any():
                    self.left_out.append(f"{image.name}: no pores with g in [{fitter.g_min:g}, {fitter.g_top:.3g}]")
                    continue
                w, g = w[keep].astype(np.float64), g[keep].astype(np.float64)
                bins = np.searchsorted(grid, g, side="left")       # counted at every grid point >= g
                log_g = np.log(g) - log_top                          # <= 0: no overflow
                table = np.empty((len(q_scan), len(grid)))
                for k, q in enumerate(q_scan):
                    table[k] = np.cumsum(np.bincount(bins, weights=w * np.exp(q * log_g), minlength=len(grid)))
                tables.append(table)
                self.sections.append(Section(sample.id, image.name))
            self.cracks[sample.id] = crack_stresses([sample], fitter.g_min, fitter.g_top)
            report(f"  tables {sample.id}: done")
        self.cum = np.array(tables)                                  # (sections, q, grid)
        self.ids = sorted({s.id for s in self.sections})
        self.of_id = {i: [k for k, s in enumerate(self.sections) if s.id == i] for i in self.ids}

    def model(self, copies: np.ndarray, weight: str) -> np.ndarray:
        """F_q on the grid for every q of the scan (q, grid); copies: (k, sections) counts, one row per
        drawn copy of an ID."""
        if weight == "pore":
            total = np.tensordot(copies.sum(axis=0), self.cum, axes=1)          # (q, grid)
            return total / total[:, -1:]
        per_copy = np.tensordot(copies, self.cum, axes=1)                       # (k, q, grid)
        return (per_copy / per_copy[:, :, -1:]).mean(axis=0)

    def id_of(self, row: np.ndarray) -> str:
        return self.sections[int(np.flatnonzero(row)[0])].id

    def crack_g(self, copies: np.ndarray) -> np.ndarray:
        """Crack stresses of the IDs of the draw (once per copy)."""
        parts = [self.cracks[self.id_of(row)] for row in copies]
        return np.concatenate(parts) if parts else np.empty(0)


def fit_q(model: np.ndarray, targets: np.ndarray, q_scan: np.ndarray) -> list[tuple[float, float, bool]]:
    """(q, rms, at the edge of the q range) per curve: minimum of the RMS on the scan, refined by a
    parabola through the minimum and its neighbours."""
    rms = np.sqrt(np.mean((model[None, :, :] - targets[:, None, :]) ** 2, axis=2))   # (curves, q)
    results = []
    for row in rms:
        best = int(np.nanargmin(row))
        q = float(q_scan[best])
        at_limit = best in (0, len(q_scan) - 1)
        if not at_limit:
            y0, y1, y2 = row[best - 1], row[best], row[best + 1]
            curvature = y0 - 2 * y1 + y2
            if curvature > 0:
                q += float(np.clip(0.5 * (y0 - y2) / curvature, -0.5, 0.5)) * (q_scan[best + 1] - q_scan[best])
        results.append((q, float(row[best]), at_limit))
    return results


def _copies_of_ids(tables: Tables, ids) -> np.ndarray:
    """One row per drawn ID: all its sections once."""
    copies = np.zeros((len(ids), len(tables.sections)))
    for row, image_id in enumerate(ids):
        copies[row, tables.of_id[image_id]] = 1
    return copies


def _copies_of_sections(tables: Tables, drawn) -> np.ndarray:
    """Drawn sections (indices, repeats allowed) grouped by their ID: one row per ID present."""
    counts = np.bincount(np.asarray(drawn, int), minlength=len(tables.sections))
    present = [i for i in tables.ids if counts[tables.of_id[i]].sum()]
    copies = np.zeros((len(present), len(tables.sections)))
    for row, image_id in enumerate(present):
        index = tables.of_id[image_id]
        copies[row, index] = counts[index]
    return copies


def draw(tables: Tables, settings: dict, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray | None]:
    """One run: (copies used for the fit, copies left out or None)."""
    unit, n_ids, n_sections = settings["unit"], len(tables.ids), len(tables.sections)
    if settings["mode"] == "bootstrap":
        if unit == "id":
            return _copies_of_ids(tables, rng.choice(tables.ids, n_ids)), None
        if unit == "image":
            return _copies_of_sections(tables, rng.integers(0, n_sections, n_sections)), None
        rows = []                                                  # hierarchical
        for image_id in rng.choice(tables.ids, n_ids):
            own = tables.of_id[image_id]
            row = np.zeros(n_sections)
            np.add.at(row, rng.choice(own, len(own)), 1)
            rows.append(row)
        return np.array(rows), None
    units = tables.ids if unit == "id" else list(range(n_sections))
    order = rng.permutation(len(units))
    size = min(max(round(float(settings["keep_fraction"]) * len(units)), 1), len(units) - 1)
    kept, out = order[:size], order[size:]
    if unit == "id":
        return (_copies_of_ids(tables, [units[k] for k in kept]),
                _copies_of_ids(tables, [units[k] for k in out]))
    return _copies_of_sections(tables, kept), _copies_of_sections(tables, out)


def describe(tables: Tables, copies: np.ndarray | None) -> str:
    """The images as text, one entry per copy of an ID: 'ID: image, image×2'."""
    if copies is None:
        return ""
    texts = []
    for row in copies:
        used = np.flatnonzero(row)
        texts.append(f"{tables.id_of(row)}: " + ", ".join(
            tables.sections[k].image + (f"×{int(row[k])}" if row[k] > 1 else "") for k in used))
    return "; ".join(sorted(texts))


def _ranked(table: pd.DataFrame) -> pd.DataFrame:
    """Column rank (1 = smallest q) per curve, the table sorted by it – rank = x of the plot."""
    table = table.sort_values(["curve", "q", "no"], na_position="last")
    table.insert(0, "rank", table.groupby("curve").cumcount() + 1)
    return table


def run(samples: list[Sample], config: dict, settings: dict, report=print):
    """All runs -> (runs table, summary table, fitter, settings used)."""
    method = settings["pore_stress"]
    fitter = Fitter(samples, config)
    if not fitter.curves:
        raise ValueError(f"nothing to fit (config.yaml fit.target = {fitter.target}): no curves / crack origins")
    full = fitter.fit(method)
    if not full.ok:
        raise ValueError(f"no fit with all data: {full.note}")
    report(f"tables of F_q for {len(fitter.q_scan)} q values ...")
    tables = Tables(fitter, samples, method, report)
    for text in tables.left_out:
        report(f"  left out: {text}")
    if len(tables.ids) < 2:
        raise ValueError(f"only {len(tables.ids)} ID with pores in the range – nothing to draw")
    weight, by_cracks = config["fit"]["weight"], fitter.target == CRACKS
    names = [c.name for c in fitter.curves]

    def fit(copies: np.ndarray):
        """[(q, rms, at limit)] per curve and the number of cracks of the target (cracks) or None."""
        if by_cracks:
            g = tables.crack_g(copies)
            curves = crack_curve(g, fitter.grid)
            if not curves:
                return [(math.nan, math.nan, False)], 0
            return fit_q(tables.model(copies, weight), np.array([curves[0].values]), fitter.q_scan), len(g)
        targets = np.array([c.values for c in fitter.curves])
        return fit_q(tables.model(copies, weight), targets, fitter.q_scan), None

    fast, _ = fit(_copies_of_ids(tables, tables.ids))

    seed = settings["seed"]
    if seed is None:
        seed = int(np.random.SeedSequence().entropy % 2**32)
    rng = np.random.default_rng(int(seed))
    rows, seen = [], set()
    runs = int(settings["runs"])
    for number in range(1, runs + 1):
        used, out = draw(tables, settings, rng)
        text = describe(tables, used)
        seen.add(text)
        results, n_cracks = fit(used)
        for name, (q, rms, at_limit) in zip(names, results):
            row = {"no": number, "curve": name, "q": q, "rms_%": 100 * rms, "at_q_limit": at_limit,
                   "ids": int(len(used)), "sections": int(used.sum())}
            if by_cracks:
                row["cracks"] = n_cracks
            row["images_used"] = text
            if out is not None:
                row["images_left_out"] = describe(tables, out)
            rows.append(row)
        if number % max(1, runs // 10) == 0:
            report(f"  {number} / {runs} runs")
    table = _ranked(pd.DataFrame(rows))

    level = float(settings["confidence"])
    summary = []
    for name, result, (q_fast, _, _) in zip(names, full.results, fast):
        q = table.loc[table["curve"] == name, "q"].dropna().to_numpy()
        own = table[table["curve"] == name]
        summary.append({
            "curve": name, "q_all_data": result.q, "q_all_data_scan": q_fast, "rms_all_data_%": 100 * result.rms,
            "runs": runs, "fits": len(q), "different_draws": len(seen),
            "mean": q.mean() if len(q) else math.nan, "std": q.std(ddof=1) if len(q) > 1 else math.nan,
            "median": np.median(q) if len(q) else math.nan,
            f"p{(100 - level) / 2:g}": np.percentile(q, (100 - level) / 2) if len(q) else math.nan,
            f"p{(100 + level) / 2:g}": np.percentile(q, (100 + level) / 2) if len(q) else math.nan,
            "at_q_limit_%": 100 * own["at_q_limit"].mean()})
    used = {**settings, "seed": seed, "target": fitter.target, "weight": weight, "g_min": fitter.g_min,
            "g_top": fitter.g_top, "q_min": float(fitter.q_scan[0]), "q_max": float(fitter.q_scan[-1]),
            "q_step": float(fitter.q_scan[1] - fitter.q_scan[0]) if len(fitter.q_scan) > 1 else math.nan,
            "ids": len(tables.ids), "sections": len(tables.sections)}
    return table, pd.DataFrame(summary), fitter, used
