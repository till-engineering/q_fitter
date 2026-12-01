"""Fit: curves made from the model with known n, m must give them back; fixed parameters stay; the
stability analysis fits with the same code."""

import numpy as np
import pytest

from q_fitter.curves import Curve
from q_fitter.fit import Fitter
from q_fitter.stability import draw, influence, run, summarize

from .conftest import make_config


def fitter_for(samples, curves_from, **fixed):
    """Fitter with target formula whose curves are the model of the data at the given (n, m)."""
    fitter = Fitter(samples, make_config("formula", **fixed))
    fitter.formula_curves = [Curve(f"n={n:g}, m={m:g}", fitter.model("area", n, m)) for n, m in curves_from]
    return fitter


@pytest.mark.parametrize("n, m", [(8, 0.6), (20, 0.8), (3, 0.5), (40, 0.9)])
def test_recovers_both(samples, n, m):
    fitter = fitter_for(samples, [(n, m)])
    (result,) = fitter.fit("area").results
    assert result.rms < 1e-6
    assert result.n == pytest.approx(n, rel=1e-3)
    assert result.m == pytest.approx(m, rel=1e-3)


def test_power_law_flags_m_undetermined(samples):
    """Large m: W = σ^n, every large m fits the same – n is found, m is reported as not determined."""
    fitter = fitter_for(samples, [(12, 1e6)])
    (result,) = fitter.fit("area").results
    assert result.rms < 1e-4
    assert result.n == pytest.approx(12, rel=1e-3)
    assert result.undetermined == ("m",)


@pytest.mark.parametrize("n, m", [(8, 0.6), (20, 0.8)])
def test_determined_when_identifiable(samples, n, m):
    (result,) = fitter_for(samples, [(n, m)]).fit("area").results
    assert result.undetermined == ()


def test_fixed_m(samples):
    fitter = fitter_for(samples, [(15, 0.7)], m_fixed=0.7)
    (result,) = fitter.fit("area").results
    assert result.m == 0.7
    assert result.n == pytest.approx(15, rel=1e-3)
    assert fitter.fit("area").scan.names == ("n",)


def test_both_fixed(samples):
    fitter = fitter_for(samples, [(15, 0.7)], n_fixed=15.0, m_fixed=0.7)
    fit = fitter.fit("area")
    (result,) = fit.results
    assert (result.n, result.m) == (15.0, 0.7)
    assert result.rms < 1e-9
    assert fit.scan is None


def test_field_below_one(samples):
    """A field reaching only 0.98: the curve up to 1, cut and scaled to [0.5, 0.98], gives the same n, m."""
    full = fitter_for(samples, [])
    config = make_config("formula")
    config["fit"]["sigma_max"] = 0.98                 # same effect as a field whose maximum is 0.98
    short = Fitter(samples, config)
    curve = np.interp(short.grid, full.grid, full.model("area", 10, 0.7))
    short.formula_curves = [Curve("cut", (curve - curve[0]) / (curve[-1] - curve[0]))]
    (result,) = short.fit("area").results
    assert result.n == pytest.approx(10, rel=0.03)
    assert result.m == pytest.approx(0.7, rel=0.03)


def test_crack_target(samples):
    fitter = Fitter(samples, make_config("cracks"))
    fit = fitter.fit("area")
    assert fit.ok and len(fit.results) == 1
    assert np.isfinite(fit.results[0].n)


def test_stability_uses_fit(samples):
    """A draw that takes everything once gives exactly the fit of all data."""
    fitter = Fitter(samples, make_config("cracks"))
    pool = fitter.pool("area")
    (full,) = fitter.fit("area").results
    (again,), _ = fitter.fit_selection(pool, pool.everything())
    assert (again.n, again.m, again.rms) == (full.n, full.m, full.rms)


@pytest.mark.parametrize("mode, unit", [("bootstrap", "id"), ("bootstrap", "image"), ("bootstrap", "hierarchical"),
                                        ("exclude", "id"), ("exclude", "image")])
def test_draws(samples, mode, unit):
    fitter = Fitter(samples, make_config("cracks"))
    pool = fitter.pool("area")
    settings = {"mode": mode, "unit": unit, "keep_fraction": 0.6}
    used, out = draw(pool, settings, np.random.default_rng(0))
    assert used.sections.shape == (len(pool.sections),) and used.cracks.shape == (len(pool.ids),)
    if mode == "bootstrap" and unit != "image":
        assert used.cracks.sum() == len(pool.ids)
    if mode == "exclude":
        assert np.all(used.sections + out.sections == 1)
    # an ID counts its cracks only if one of its sections is in
    present = np.bincount(pool.section_id, weights=used.sections, minlength=len(pool.ids)) > 0
    assert np.all((used.cracks > 0) == present)


def test_runs_and_influence(samples):
    fitter = Fitter(samples, make_config("cracks"))
    settings = {"pore_stress": "area", "mode": "bootstrap", "unit": "id", "runs": 4, "seed": 1,
                "keep_fraction": 0.8, "confidence": 90}
    table, summary, different = run(fitter, settings, report=lambda *_: None)
    assert len(table) == 4 and set(summary["parameter"]) == {"n", "m"}
    ids, pores = influence(fitter, "area", 5, report=lambda *_: None)
    assert len(ids) == len(samples) and len(pores) == 5
    assert {"dn", "dm", "n_without", "m_without"} <= set(ids.columns)
    assert pores["share_%"].is_monotonic_decreasing


def test_summary_without_runs(samples):
    fitter = Fitter(samples, make_config("cracks"))
    import pandas as pd
    summary = summarize(fitter, fitter.fit("area").results, pd.DataFrame(), 95)
    assert summary["fits"].tolist() == [0, 0]


@pytest.mark.parametrize("n, m", [(8, 0.6), (20, 0.8)])
def test_recovers_with_weight_by_cracks(samples, n, m):
    fitter = Fitter(samples, make_config("formula", weight="cracks"))
    fitter.formula_curves = [Curve("c", fitter.model("area", n, m))]
    (result,) = fitter.fit("area").results
    assert result.n == pytest.approx(n, rel=1e-3) and result.m == pytest.approx(m, rel=1e-3)


def test_stability_and_influence_with_weight_by_cracks(samples):
    fitter = Fitter(samples, make_config("cracks", weight="cracks"))
    settings = {"pore_stress": "area", "mode": "bootstrap", "unit": "hierarchical", "runs": 3, "seed": 1,
                "keep_fraction": 0.8, "confidence": 90}
    table, _, _ = run(fitter, settings, report=lambda *_: None)
    assert table["n"].notna().all()
    ids, pores = influence(fitter, "area", 4, report=lambda *_: None)
    assert len(ids) == len(samples) and len(pores) == 4
