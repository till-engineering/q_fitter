"""Stability of the fitted k, λ (stability_main.py, settings: stability.yaml). Every fit here is
Fitter.fit_selection – the same code as the fit in the window, only on other data (pool.Selection).

Runs: the data is drawn again at random many times and k, λ are fitted for every draw:

    bootstrap   as many units as there are, with replacement -> spread = uncertainty of the
                parameters of all data; confidence interval = percentiles of the runs
    exclude     a random share of the units is left out (keep_fraction is kept), fitted to the rest
                -> how much the parameters depend on which samples are in

    unit id            whole IDs with all their sections and their cracks
         image         single sections of all IDs together; the cracks of an ID count (once) as
                       long as one of its sections is in (an ID without pore results: always)
         hierarchical  IDs with replacement, then the sections of every drawn ID with replacement
                       (only bootstrap)

With fit.target = cracks the target is made from the cracks of the IDs in the draw (an ID drawn
twice counts its cracks twice); with formula the curves are the same for every draw.

Influence (all data, no random): every ID is left out once (its sections and cracks) and fitted again;
the pores with the largest contribution w·W(σ) at the fitted parameters (influence.pores) are left out
one by one and fitted again, starting from the result of all data (leaving one pore out moves the
minimum only a little). Influence of an ID / pore = change of k, λ when it is left out.
"""

import math

import numpy as np
import pandas as pd
import yaml

from .config import METHODS, PROJECT_DIR, RUN, require
from .fit import Fitter, Result
from .pool import Pool, Selection

CONFIG = PROJECT_DIR / "stability.yaml"
MODES = ("bootstrap", "exclude")
UNITS = ("id", "image", "hierarchical")


def load_settings() -> dict:
    with open(CONFIG, encoding="utf-8") as file:
        settings = yaml.safe_load(file) or {}
    require(settings, ("pore_stress", "mode", "unit", "runs", "keep_fraction", "seed", "confidence",
                       "influence.pores", "influence.top", "output_dir"), "stability.yaml")
    checks =(("pore_stress", (RUN, *METHODS)), ("mode", MODES), ("unit", UNITS))
    for key, allowed in checks:
        if settings[key] not in allowed:
            raise ValueError(f"stability.yaml {key}: '{settings[key]}' – allowed: {', '.join(allowed)}")
    if settings["mode"] == "exclude" and settings["unit"] == "hierarchical":
        raise ValueError("stability.yaml: unit hierarchical only with mode bootstrap")
    if not 0 < float(settings["keep_fraction"]) < 1:
        raise ValueError("stability.yaml keep_fraction: 0 < fraction < 1 needed")
    if not 0 < float(settings["confidence"]) < 100:
        raise ValueError("stability.yaml confidence: 0 < confidence < 100 needed")
    if int(settings["runs"]) < 0:
        raise ValueError("stability.yaml runs: at least 0")
    influence = settings["influence"]
    if int(influence["pores"]) < 0 or int(influence["top"]) < 1:
        raise ValueError("stability.yaml influence: pores >= 0, top >= 1 needed")
    return settings


# -------------------------------------------------------------------------------- draws

def draw(pool: Pool, settings: dict, rng: np.random.Generator) -> tuple[Selection, Selection | None]:
    """One run: (selection used for the fit, selection left out or None)."""
    unit, n_ids, n_sections = settings["unit"], len(pool.ids), len(pool.sections)
    if settings["mode"] == "bootstrap":
        if unit == "id":
            copies = np.bincount(rng.integers(0, n_ids, n_ids), minlength=n_ids).astype(float)
            return Selection(copies[pool.section_id], copies), None
        if unit == "image":
            return _of_sections(pool, np.bincount(rng.integers(0, n_sections, n_sections), minlength=n_sections)), None
        sections, cracks = np.zeros(n_sections), np.zeros(n_ids)        # hierarchical
        for index in rng.integers(0, n_ids, n_ids):
            own = np.flatnonzero(pool.section_id == index)
            np.add.at(sections, rng.choice(own, len(own)), 1)
            cracks[index] += 1
        return Selection(sections, cracks), None
    count = n_ids if unit == "id" else n_sections
    size = min(max(round(float(settings["keep_fraction"]) * count), 1), count - 1)
    kept = np.zeros(count)
    kept[rng.permutation(count)[:size]] = 1
    if unit == "id":
        return Selection(kept[pool.section_id], kept), Selection(1 - kept[pool.section_id], 1 - kept)
    return _of_sections(pool, kept), _of_sections(pool, 1 - kept, left_out=True)


def _of_sections(pool: Pool, sections: np.ndarray, left_out: bool = False) -> Selection:
    """Sections drawn (counts): the cracks of an ID count once if one of its sections is in; an ID
    without sections (only cracks) has nothing to draw, its cracks always count (so it is never in
    the left-out part)."""
    sections = np.asarray(sections, dtype=float)
    present = np.bincount(pool.section_id, weights=sections, minlength=len(pool.ids)) > 0
    without = np.bincount(pool.section_id, minlength=len(pool.ids)) == 0
    return Selection(sections, (present | (without & (not left_out))).astype(float))


def units(pool: Pool, settings: dict) -> int:
    """Number of units that are drawn (IDs, or sections for unit image)."""
    return len(pool.sections) if settings["unit"] == "image" else len(pool.ids)


def describe(pool: Pool, selection: Selection | None) -> str:
    """The data of a selection as text: 'ID: image, image×2' (ID×2: its cracks twice)."""
    if selection is None:
        return ""
    texts = []
    for index, name in enumerate(pool.ids):
        own = np.flatnonzero(pool.section_id == index)
        used = [k for k in own if selection.sections[k] > 0]
        if not used and selection.cracks[index] <= 0:
            continue
        copies = selection.cracks[index]
        head = name + (f"×{copies:g}" if copies > 1 else "")
        texts.append(f"{head}: " + ", ".join(pool.sections[k].image.name + (
            f"×{selection.sections[k]:g}" if selection.sections[k] > 1 else "") for k in used))
    return "; ".join(texts)


# -------------------------------------------------------------------------------- runs

def run(fitter: Fitter, settings: dict, report=print) -> tuple[pd.DataFrame, pd.DataFrame, int]:
    """All runs -> (runs table, summary table, number of different draws)."""
    method = settings["pore_stress"]
    pool = fitter.pool(method)
    full = fitter.fit(method)
    if not full.ok:
        raise ValueError(f"no fit with all data: {full.note}")
    if units(pool, settings) < 2:
        kind = "sections" if settings["unit"] == "image" else "IDs"
        raise ValueError(f"only {units(pool, settings)} {kind} – nothing to draw (stability.yaml unit)")
    seed = settings["seed"]
    rng = np.random.default_rng(None if seed is None else int(seed))
    rows, seen = [], set()
    runs = int(settings["runs"])
    for number in range(1, runs + 1):
        used, out = draw(pool, settings, rng)
        text = describe(pool, used)
        seen.add(text)
        results, _ = fitter.fit_selection(pool, used)
        # the curve of a run is named by the curve of all data (by position): with target cracks the
        # curve of a draw has its own name (its number of cracks), the summary groups by this name
        for base, result in zip(full.results, results):
            rows.append({"no": number, **_values(base.curve.name, result),
                         "ids": int(np.count_nonzero(used.cracks)), "sections": float(used.sections.sum()),
                         "cracks": float(np.repeat(used.cracks, pool.crack_counts.astype(int)).sum()),
                         "images_used": text, "images_left_out": describe(pool, out)})
        if number % max(1, runs // 10) == 0:
            report(f"  {number} / {runs} runs")
    table = pd.DataFrame(rows)
    return table, summarize(fitter, full.results, table, float(settings["confidence"])), len(seen)


def _values(curve: str, result: Result) -> dict:
    return {"curve": curve, "k": result.k, "lambda": result.lam, "rms_%": 100 * result.rms,
            "at_limit": ", ".join(result.at_limit), "undetermined": ", ".join(result.undetermined)}


def summarize(fitter: Fitter, full: list[Result], table: pd.DataFrame, level: float) -> pd.DataFrame:
    """Per curve and free parameter: value of all data and the spread of the runs."""
    low, high = (100 - level) / 2, (100 + level) / 2
    rows = []
    for result in full:
        own = table[table["curve"] == result.curve.name] if len(table) else table
        for parameter in fitter.free:
            name = parameter.name
            values = own[name].dropna().to_numpy() if len(own) else np.empty(0)
            rows.append({
                "curve": result.curve.name, "parameter": name, "all_data": result.value(name),
                "rms_all_data_%": 100 * result.rms, "fits": len(values),
                "mean": values.mean() if len(values) else math.nan,
                "std": values.std(ddof=1) if len(values) > 1 else math.nan,
                "median": np.median(values) if len(values) else math.nan,
                f"p{low:g}": np.percentile(values, low) if len(values) else math.nan,
                f"p{high:g}": np.percentile(values, high) if len(values) else math.nan,
                "undetermined_all_data": name in result.undetermined,
                "at_limit_%": _share(own, "at_limit", name), "undetermined_%": _share(own, "undetermined", name)})
    return pd.DataFrame(rows)


def _share(table: pd.DataFrame, column: str, name: str) -> float:
    """% of the runs whose column (names joined by ', ') holds the parameter."""
    if not len(table):
        return math.nan
    return 100 * table[column].map(lambda text: name in text.split(", ")).mean()


# -------------------------------------------------------------------------------- influence

def influence(fitter: Fitter, method: str, pores: int, report=print) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Leave-one-out of every ID and of the `pores` largest pores -> (IDs table, pores table): per
    curve the parameters without the ID / pore and their change against all data."""
    pool = fitter.pool(method)
    full = fitter.fit(method)
    if not full.ok:
        raise ValueError(f"no fit with all data: {full.note}")
    crack_counts = [len(c) for c in pool.cracks]

    id_rows = []
    for index, name in enumerate(pool.ids):
        results, _ = fitter.fit_selection(pool, pool.without_id(index))
        for base, result in zip(full.results, results):
            id_rows.append({"curve": base.curve.name, "id": name,
                            "sections": int(np.count_nonzero(pool.section_id == index)),
                            "cracks": crack_counts[index], **_change(fitter, base, result)})
    report(f"  influence: {len(pool.ids)} IDs left out one by one")

    shares, candidates = [], {}
    for base in full.results:
        ranked = pool.pore_contributions(base.k, base.lam, fitter.weight)     # (section, pore, share)
        shares.append({(s, p): share for s, p, share in ranked})
        for s, p, _ in ranked[:pores]:
            candidates[(s, p)] = True
    pore_rows = []
    for count, (section, pore) in enumerate(candidates, start=1):
        results, _ = fitter.fit_selection(pool, pool.without_pore(section, pore), start=full.results)
        image = pool.sections[section].image
        for base, share, result in zip(full.results, shares, results):
            pore_rows.append({"curve": base.curve.name, "id": pool.ids[pool.sections[section].id_index],
                              "image": image.name, "pore": int(image.pore_ids[pore]),
                              "share_%": 100 * share.get((section, pore), 0.0), **_change(fitter, base, result)})
        if count % max(1, len(candidates) // 10) == 0:
            report(f"  influence: {count} / {len(candidates)} pores left out")
    return pd.DataFrame(id_rows), pd.DataFrame(pore_rows)


def _change(fitter: Fitter, base: Result, result: Result) -> dict:
    row = {}
    for parameter in fitter.free:
        name = parameter.name
        row[f"{name}_without"] = result.value(name)
        row[f"d{name}"] = result.value(name) - base.value(name)
    row["rms_without_%"] = 100 * result.rms
    return row
