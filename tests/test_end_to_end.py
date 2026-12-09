"""End-to-end test on a synthetic project in the real file formats (synthetic_project.py): loading,
fit (all pore stress methods, both weightings, truth found again), stability_main, the window with
"Save plots" and the geometry check – everything the user runs, with its own config files.

Takes about a minute (the fits of the stability analysis)."""

import os

import numpy as np
import pandas as pd
import pytest
import yaml

import q_fitter.config as config_module
import q_fitter.stability as stability_module
from q_fitter.config import PROJECT_DIR, RUN, load_config
from q_fitter.data import load_all
from q_fitter.fit import Fitter

from .synthetic_project import TRUE_LAMBDA, TRUE_K, make_project

METHODS = (RUN, "area", "centroid", "max", "mean")


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    """The synthetic project with its own config.yaml / stability.yaml (the real ones as template);
    the code reads them instead of the files of the project folder."""
    root = tmp_path_factory.mktemp("project")
    info = make_project(root)
    config = yaml.safe_load((PROJECT_DIR / "config.yaml").read_text(encoding="utf-8"))
    config["input"].update(pores_dir=str(root / "input/pores"), cracks_dir=str(root / "input/cracks"),
                           stress_fields_dir=str(root / "input/stress_fields"), stress_field="bending")
    config["fit"].update(target="cracks", weight="none")
    config["output"]["plots_dir"] = str(root / "output/plots")
    config["geometry"]["output_dir"] = str(root / "output/geometry")
    stability = yaml.safe_load((PROJECT_DIR / "stability.yaml").read_text(encoding="utf-8"))
    stability.update(runs=4, seed=3, output_dir=str(root / "output/stability"),
                     influence={"pores": 8, "top": 10})
    paths = {"config": root / "config.yaml", "stability": root / "stability.yaml"}
    patch = pytest.MonkeyPatch()
    patch.setattr(config_module, "CONFIG", paths["config"])
    patch.setattr(stability_module, "CONFIG", paths["stability"])

    def write(config_changes=None, stability_changes=None):
        own_config = {**config, "fit": {**config["fit"], **(config_changes or {})}}
        paths["config"].write_text(yaml.safe_dump(own_config, allow_unicode=True), encoding="utf-8")
        paths["stability"].write_text(yaml.safe_dump({**stability, **(stability_changes or {})}), encoding="utf-8")

    write()
    yield {"root": root, "info": info, "write": write}
    patch.undo()


@pytest.fixture(scope="module")
def samples(project):
    return load_all(load_config(), report=lambda *_: None, pictures=False)


# ------------------------------------------------------------------ loading

def test_loading(project, samples):
    by_id = {s.id: s for s in samples}
    assert sorted(by_id) == project["info"]["ids"]
    notes = {s.id: [i.note for i in s.images if i.note] for s in samples}
    assert len(by_id["S001"].images) == 3 and "no sample frame" in notes["S001"][0]
    assert "pore_index was not run" in notes["S003"][0]
    assert ["pulsating" in i.warning for i in by_id["S002"].images] == [False, True]
    assert by_id["S004"].crack_file is None and by_id["S004"].images
    assert not by_id["S006"].pore_results and len(by_id["S006"].cracks) == 3
    assert "without sample frame" in by_id["S003"].crack_note


def test_crack_counts(project, samples):
    fitter = Fitter(samples, load_config())
    assert len(fitter.crack_sigma) == project["info"]["cracks_in_range"]
    assert fitter.crack_total == project["info"]["cracks_with_position"]


# ------------------------------------------------------------------ fit

@pytest.mark.parametrize("weight", ["none", "cracks"])
def test_fit_finds_truth(samples, weight):
    """Cracks drawn ∝ W(σ) of the pore pixels at (TRUE_K, TRUE_LAMBDA): the fit with 'area' finds them
    (600 cracks: within a few percent)."""
    config = load_config()
    config["fit"]["weight"] = weight
    (result,) = Fitter(samples, config).fit("area").results
    assert result.k == pytest.approx(TRUE_K, rel=0.15)
    assert result.lam == pytest.approx(TRUE_LAMBDA, rel=0.15)
    assert not result.at_limit and not result.undetermined


@pytest.mark.parametrize("weight", ["none", "cracks"])
@pytest.mark.parametrize("method", METHODS)
def test_fit_every_method(samples, method, weight):
    config = load_config()
    config["fit"]["weight"] = weight
    fit = Fitter(samples, config).fit(method)
    assert fit.ok, fit.note
    assert all(np.isfinite([r.k, r.lam, r.rms]).all() for r in fit.results)


def test_fit_formula_target(samples):
    config = load_config()
    config["fit"]["target"] = "formula"
    fit = Fitter(samples, config).fit("area")
    assert fit.ok and len(fit.results) == len(config["fit"]["curves"])


# ------------------------------------------------------------------ stability_main

@pytest.mark.parametrize("weight, mode, unit", [("none", "exclude", "image"), ("none", "bootstrap", "id"),
                                                ("cracks", "bootstrap", "hierarchical"),
                                                ("cracks", "exclude", "id")])
def test_stability_main(project, weight, mode, unit):
    import stability_main
    project["write"]({"weight": weight}, {"mode": mode, "unit": unit})
    try:
        assert stability_main.main() == 0
    finally:
        project["write"]()
    folder = project["root"] / "output/stability"
    name = f"stability_{mode}_{unit}_run_weight-{weight}"
    sheets = pd.read_excel(folder / f"{name}.xlsx", sheet_name=None)
    assert set(sheets) == {"Summary", "Runs", "Influence IDs", "Influence pores", "Settings", "Curves", "Cracks", "Fit"}
    assert len(sheets["Runs"]) == 4
    assert sheets["Summary"]["fits"].tolist() == [4, 4]         # every run counted for its curve
    assert sheets["Summary"]["std"].notna().all()
    assert len(sheets["Influence IDs"]) == 6                    # S001..S006 (S006: only cracks)
    assert len(sheets["Influence pores"]) == 8
    assert (folder / f"{name}.png").stat().st_size > 0
    assert list(folder.glob(f"{name}_influence_*.png"))
    for kind in ("model", "cracks", "both"):
        assert (folder / f"{name}_distribution_{kind}.png").stat().st_size > 0


def test_stability_only_influence(project):
    import stability_main
    project["write"](stability_changes={"runs": 0})
    try:
        assert stability_main.main() == 0
    finally:
        project["write"]()


# ------------------------------------------------------------------ window

@pytest.fixture(scope="module")
def qt_app():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication, QMessageBox
    patch = pytest.MonkeyPatch()
    for name in ("information", "warning"):                    # no dialog that waits for a click
        patch.setattr(QMessageBox, name, staticmethod(lambda *args, **kwargs: None))
    yield QApplication.instance() or QApplication([])
    patch.undo()


def test_window_and_save(project, qt_app):
    from q_fitter.window import Window
    config = load_config()
    samples = load_all(config, report=lambda *_: None)
    window = Window(samples, config)
    window.show()
    qt_app.processEvents()
    window.redraw_visible()
    window._to_fit()
    (result,) = window.fitter.fit("run").results
    assert window.parameters == (pytest.approx(result.k, abs=1e-4), pytest.approx(result.lam, abs=1e-4))
    for index in range(window.method.count()):                 # every pore stress method draws
        window.method.setCurrentIndex(index)
        window.redraw_visible()
    window.scroll.verticalScrollBar().setValue(window.scroll.verticalScrollBar().maximum())
    window.redraw_visible()
    window._save()
    folders = list((project["root"] / "output/plots").iterdir())
    assert len(folders) == 1
    distributions = [f"distribution_{kind}" for kind in ("model", "cracks", "both", "sliders")]
    assert sorted(p.stem for p in folders[0].glob("*.png")) == sorted(project["info"]["ids"] + ["fit"] + distributions)
    sheets = pd.read_excel(folders[0] / "fit_curves.xlsx", sheet_name=None)
    assert set(sheets) == {"Curves", "Cracks", "Fit"}
    curves, cracks = sheets["Curves"], sheets["Cracks"]
    assert len(curves) == len(window.fitter.grid) and curves.shape[1] == 4   # σ, measured, fitted, sliders
    assert np.allclose(curves.iloc[:, 1] / 100, window.fitter.curves[0].values)
    used = cracks[cracks["used"]]
    assert len(used) == len(window.fitter.crack_sigma)
    assert used["measured cumulated (%)"].iloc[-1] == pytest.approx(100)
    (saved,) = window.fitter.fit(window.method.currentData()).results      # the method shown when saved
    assert sheets["Fit"]["k"].iloc[0] == pytest.approx(saved.k)
    assert sheets["Fit"]["pore stress"].iloc[0] == window.method.currentData()
    for path in folders[0].iterdir():                          # again, with "without IDs" checked
        path.unlink()
    window.without_ids.setChecked(True)
    window._save()
    assert sorted(p.stem for p in folders[0].glob("*.png")) == sorted(["fit"] + distributions)
    assert (folders[0] / "fit_curves.xlsx").is_file()
    window.close()


def test_geometry(project, qt_app):
    from q_fitter.geometry import load_geometry
    from q_fitter.geometry_view import GeometryWindow
    config = load_config()
    geometries = {g.id: g for g in load_geometry(config)}
    assert sorted(geometries) == project["info"]["ids"]
    assert geometries["S005"].fractures[0].outline is not None
    assert "only the Excel" in geometries["S006"].fractures[0].note
    assert any("no sample frame" in text for text in geometries["S001"].missing)
    window = GeometryWindow(list(geometries.values()), config)
    window.save()
    assert (project["root"] / "output/geometry/geometry_check.xlsx").is_file()
    window.close()


# ------------------------------------------------------------------ config errors

@pytest.mark.parametrize("change, message", [
    (lambda c: c["fit"].update(weight="ids"), "fit.weight"),
    (lambda c: c["fit"].update(target="cracks2"), "fit.target"),
    (lambda c: c["weibull"]["k"].update(min=0), "weibull.k"),
    (lambda c: c["weibull"]["lambda"].update(fixed=100), "weibull.lambda.fixed"),
    (lambda c: c["input"].update(stress_field=""), "input.stress_field"),
    (lambda c: c["fit"].update(sigma_min=1.2), "sigma_min"),
])
def test_config_errors(project, change, message):
    config = yaml.safe_load(config_module.CONFIG.read_text(encoding="utf-8"))
    change(config)
    config_module.CONFIG.write_text(yaml.safe_dump(config, allow_unicode=True), encoding="utf-8")
    try:
        with pytest.raises(ValueError, match=message.replace(".", r"\.")):
            load_config()
    finally:
        project["write"]()
