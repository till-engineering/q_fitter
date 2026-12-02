"""Regression tests: one per bug found in the code review (the bug comes back -> the test fails)."""

import math

import numpy as np
import pytest
import yaml
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

import q_fitter.config as config_module
from q_fitter.curves import Curve, load_curves
from q_fitter.data import Crack, Sample, load_image
from q_fitter.fit import Fitter
from q_fitter.fitplot import FitPlot
from q_fitter.pool import Pool
from q_fitter.stability import draw, describe, run

from .conftest import BENDING, make_config, make_samples

GRID = np.linspace(0.5, 1.0, 101)


def test_model_without_underflow(samples):
    """Large k: W(0.5) = 0.5^2000 underflows to 0; the model must stay a proper curve (was 0/0 = nan)."""
    pool = Pool(samples, "area", GRID)
    for weighting in ("none", "cracks"):
        model = pool.curves(pool.prepare(pool.everything(), weighting), [2000.0, 5000.0], [10.0, 10.0])
        assert np.all(np.isfinite(model))
        assert np.allclose(model[:, -1], 1) and np.all(np.diff(model, axis=1) >= -1e-12)
    shares = [s for *_, s in pool.pore_contributions(3000.0, 10.0, "none")]
    assert shares and math.isclose(sum(shares), 1.0)


def test_minimum_at_the_edge_is_not_undetermined(samples):
    """k beyond its range: k is 'at the limit', but not 'not determined' (the end equals the best point)."""
    config = make_config("formula")
    fitter = Fitter(samples, config)
    curve = fitter.model("area", 40.0, 0.8)
    config["parameters"]["k"] = config["parameters"]["k"].__class__("k", 1.0, 20.0, False, 10.0, None)
    fitter = Fitter(samples, config)
    fitter.formula_curves = [Curve("c", curve)]
    (result,) = fitter.fit("area").results
    assert "k" in result.at_limit
    assert "k" not in result.undetermined


def test_start_without_value_scans(samples):
    fitter = Fitter(samples, make_config("cracks"))
    pool = fitter.pool("area")
    (full,) = fitter.fit("area").results
    bad = [type(full)(full.curve, math.nan, math.nan, math.nan)]
    (result,), _ = fitter.fit_selection(pool, pool.everything(), start=bad)
    assert result.k == pytest.approx(full.k, rel=1e-6) and result.lam == pytest.approx(full.lam, rel=1e-6)


def test_curve_names_unique():
    with pytest.raises(ValueError, match="more than once"):
        load_curves([{"name": "A", "formula": "x"}, {"name": "A", "formula": "x^2"}], GRID)


def test_exclude_needs_two_units():
    samples = make_samples(seed=2, ids=1, sections=1)
    samples.append(Sample("S900", BENDING, pore_results=False, cracks=[Crack("C1", "f", 0.5, 0.98)]))
    fitter = Fitter(samples, make_config("cracks"))
    settings = {"pore_stress": "area", "mode": "exclude", "unit": "image", "runs": 2, "seed": 1,
                "keep_fraction": 0.5, "confidence": 90}
    with pytest.raises(ValueError, match="only 1 sections"):
        run(fitter, settings, report=lambda *_: None)


def test_crack_only_id_never_left_out():
    samples = make_samples(seed=2, ids=2, sections=2)
    samples.append(Sample("S900", BENDING, pore_results=False, cracks=[Crack("C1", "f", 0.5, 0.98)]))
    pool = Fitter(samples, make_config("cracks")).pool("area")
    used, out = draw(pool, {"mode": "exclude", "unit": "image", "keep_fraction": 0.5}, np.random.default_rng(0))
    assert used.cracks[-1] == 1 and out.cracks[-1] == 0
    assert "S900" in describe(pool, used) and "S900" not in describe(pool, out)


def test_run_without_seed(samples):
    fitter = Fitter(samples, make_config("cracks"))
    settings = {"pore_stress": "area", "mode": "bootstrap", "unit": "id", "runs": 2, "seed": None,
                "keep_fraction": 0.8, "confidence": 90}
    table, _, _ = run(fitter, settings, report=lambda *_: None)
    assert len(table) == 2


def _labels_file(folder):
    import cv2
    labels = np.zeros((40, 100), np.uint16)
    labels[5:9, 10:14] = 1
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "labels.tif").write_bytes(cv2.imencode(".tif", labels)[1].tobytes())
    return labels


ROW = {"image": "img", "frame_length_px": 100.0, "frame_thickness_px": 40.0, "frame_angle_deg": 0.0,
       "frame_origin_px": [40.0, 0.0], "sample_area_outer_px2": 2000.0, "sample_area_inner_px2": 2000.0,
       "pore_stress": "area", "stress_field": "bending"}
PLOT = {"picture_margin": 0.04, "picture_scale": 1.0, "picture_min_px": 100}


def test_incomplete_frame_has_a_reason(tmp_path):
    _labels_file(tmp_path)
    image = load_image(tmp_path, {**ROW, "frame_thickness_px": None}, BENDING, PLOT, pictures=False)
    assert not image.ok and "frame_thickness_px" in image.note


def test_missing_sample_area_keeps_the_section(tmp_path):
    _labels_file(tmp_path)
    image = load_image(tmp_path, {**ROW, "sample_area_outer_px2": None}, BENDING, PLOT, pictures=False)
    assert image.ok and math.isnan(image.sample_area_px2)


def test_roi_mask_of_other_size(tmp_path):
    import cv2
    _labels_file(tmp_path)
    (tmp_path / "roi_mask.tif").write_bytes(cv2.imencode(".tif", np.full((10, 10), 255, np.uint8))[1].tobytes())
    image = load_image(tmp_path, ROW, BENDING, PLOT, pictures=True)
    assert image.ok and image.picture is not None


def test_fit_panel_with_exact_fit(samples):
    """RMS 0 (curve = model): the contour levels would all be 0 (matplotlib error)."""
    fitter = Fitter(samples, make_config("formula"))
    fitter.formula_curves = [Curve("exact", fitter.model("area", 10.0, 0.8))]
    fit = fitter.fit("area")
    fit.results[0].rms = 0.0
    figure = Figure(figsize=(16, 3.2), layout="constrained")
    FigureCanvasAgg(figure)
    FitPlot(figure, fitter).show(fit, 10.0, 0.8, 0)
    figure.canvas.draw()


def test_missing_setting_is_named(tmp_path, monkeypatch):
    config = yaml.safe_load((config_module.PROJECT_DIR / "config.yaml").read_text(encoding="utf-8"))
    del config["weibull"]
    config["q"] = {"min": 0, "max": 100}                   # an old config.yaml
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config, allow_unicode=True), encoding="utf-8")
    monkeypatch.setattr(config_module, "CONFIG", path)
    with pytest.raises(ValueError, match="weibull.k.min"):
        config_module.load_config()


def test_to_fit_sets_fixed_parameter(samples, monkeypatch):
    """'→ fit' puts a fixed parameter back to its fixed value (the value the fit used)."""
    import os
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication
    from q_fitter.window import ParameterControl
    QApplication.instance() or QApplication([])
    parameter = make_config("cracks", lam_fixed=0.8)["parameters"]["lambda"]
    control = ParameterControl(parameter, 500, lambda: None)
    control.set_value(3.0)                                  # the user moved the slider
    control.set_value(0.8)
    assert control.value == pytest.approx(0.8)
    small = parameter.__class__("lambda", 0.00005, 1.0, True, 0.001, None)
    assert ParameterControl(small, 500, lambda: None).spin.decimals() >= 7
