"""The plots draw without errors for every combination of free / fixed parameters (no screen needed)."""

import os

import numpy as np
import pytest
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from q_fitter.distplot import save_distributions
from q_fitter.fit import Fitter
from q_fitter.fitplot import FitPlot
from q_fitter.plot import SamplePlot
from q_fitter.stability import influence, run
from q_fitter.stabilityplot import add_ranks, plot_influence, plot_runs

from .conftest import make_config, make_samples

PLOT = {"top": 10, "numbered": 5, "red_top": 3, "picture_labels": "rank", "pareto_min_px": 300,
        "pareto_min_share": 0.25, "max_height_ratio": 0.9, "min_height_px": 300, "picture_scale": 0.1,
        "picture_min_px": 200, "picture_margin": 0.04, "font_size": 9, "pi_factor": 1.0e5}


@pytest.fixture(scope="module")
def pictured():
    """Synthetic samples with a picture and pore positions (as data.load_image makes them)."""
    samples = make_samples(seed=5, ids=3, pores=60)
    for sample in samples:
        for image in sample.images:
            image.picture = np.full((60, 300, 3), 200, np.uint8)
            image.length_px, image.thickness_px, image.scale = 300.0, 60.0, 1.0
            image.pore_xy = np.column_stack([image.pore_xi * 300, (1 - image.pore_zeta) * 60])
    return samples


@pytest.mark.parametrize("fixed", [{}, {"lam_fixed": 0.8}, {"k_fixed": 10.0}, {"k_fixed": 10.0, "lam_fixed": 0.8}])
def test_fit_panel(samples, fixed):
    fitter = Fitter(samples, make_config("cracks", **fixed))
    figure = Figure(figsize=(16, 3.2), layout="constrained")          # as in the window
    FigureCanvasAgg(figure)
    plot = FitPlot(figure, fitter)
    for k, lam in ((10, 0.8), (30, 3.0)):             # twice: the colour bar is replaced, not added
        plot.show(fitter.fit("area"), k, lam, 0)
        figure.canvas.draw()


def test_sample_plot(pictured):
    figure = Figure(dpi=100, figsize=(14, 4))
    FigureCanvasAgg(figure)
    plot = SamplePlot(figure, pictured[0], PLOT)
    figure.set_size_inches(14, plot.height_for(1400, 800, 300) / 100)
    plot.set_parameters(12, 0.7, "area")
    figure.canvas.draw()
    assert "k = 12, λ = 0.7" in plot.bars.get_title(loc="left")


def test_stability_plots(samples, tmp_path):
    fitter = Fitter(samples, make_config("cracks"))
    settings = {"pore_stress": "area", "mode": "exclude", "unit": "id", "runs": 3, "seed": 2,
                "keep_fraction": 0.6, "confidence": 90}
    table, summary, _ = run(fitter, settings, report=lambda *_: None)
    plot_runs(add_ranks(table, ["k", "lambda"]), summary, ["k", "lambda"], "title", tmp_path / "runs.png")
    ids, pores = influence(fitter, "area", 8, report=lambda *_: None)
    (result,) = fitter.fit("area").results
    plot_influence(ids, pores, result.curve.name, ["k", "lambda"], {"k": result.k, "lambda": result.lam}, 5, "title",
                   tmp_path / "influence.png")
    assert (tmp_path / "runs.png").stat().st_size > 0 and (tmp_path / "influence.png").stat().st_size > 0


@pytest.mark.parametrize("target", ["cracks", "formula"])
def test_distribution_plots(samples, tmp_path, target):
    curves = [{"name": "cubic", "formula": "y = -1600x^3 + 3600x^2 - 2400x + 500"},
              {"name": "linear", "formula": "200x - 100"}] if target == "formula" else None
    fitter = Fitter(samples, make_config(target, curves=curves))
    paths = save_distributions(fitter, fitter.fit("area"), 10, lambda kind: tmp_path / f"{kind}.png", 60)
    assert sorted(p.stem for p in paths) == ["both", "cracks", "model"]          # no sliders: no slider plot
    paths = save_distributions(fitter, fitter.fit("area"), 10, lambda kind: tmp_path / f"{kind}.png", 60, (12.0, 0.8))
    assert sorted(p.stem for p in paths) == ["both", "cracks", "model", "sliders"]
    assert all(p.stat().st_size > 0 for p in paths)
    result = fitter.fit("area").results[0]
    model = fitter.model("area", result.k, result.lam)
    shares = np.diff(np.interp(np.linspace(0.5, fitter.sigma_top, 11), fitter.grid, model))
    assert shares.sum() == pytest.approx(1.0, abs=1e-9)       # the classes cover the whole compared range


def test_window(pictured):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication

    from q_fitter.window import Window
    app = QApplication.instance() or QApplication([])
    config = {**make_config("cracks"), "plot": PLOT, "stress": {"pore_stress": "area"},
              "weibull": {"slider_steps": 500}, "output": {"plots_dir": "unused", "dpi": 100}}
    config["fit"]["panel_height_px"] = 300
    window = Window(pictured, config)
    window.show()
    app.processEvents()
    window.redraw_visible()
    window._to_fit()
    (result,) = window.fitter.fit("area").results
    assert window.parameters == (pytest.approx(result.k, abs=1e-4), pytest.approx(result.lam, abs=1e-4))
    window.controls["lambda"].slider.setValue(0)
    assert window.controls["lambda"].value == pytest.approx(0.05)
    window.close()
