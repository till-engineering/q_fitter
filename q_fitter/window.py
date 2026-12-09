"""Main window: on top one control per Weibull parameter (k, λ: slider + number field) and one pore
stress switch for all IDs, below all IDs, each ID one plot over the full width (Pareto of all its
sections + the pictures of all its sections). The plot height follows from the width (pictures as
large as possible, at most max_height_ratio of the visible height). Only the plots in view are
redrawn when a parameter changes (the others when they are scrolled into view). On top (button
"Fit"): the fit of k, λ to the measured crack curves (FIT.md); "→ fit" puts the controls on the fitted
values of the chosen curve. "Save plots" writes every plot as shown to output.plots_dir, with the
compared distributions (fit_curves.xlsx, distribution_*.png)."""

import math
from pathlib import Path

import matplotlib
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtCore import QPoint, Qt, QTimer
from PySide6.QtWidgets import (QAbstractSpinBox, QApplication, QCheckBox, QComboBox, QDoubleSpinBox, QHBoxLayout,
                               QLabel, QMainWindow, QMessageBox, QPushButton, QScrollArea, QSizePolicy, QSlider,
                               QVBoxLayout, QWidget)

from .config import METHODS, RUN, Parameter, resolve
from .distplot import save_distributions
from .fit import Fitter, write_tables
from .fitplot import FitPlot
from .plot import STYLE, SamplePlot, section_color, section_letter

REDRAW_DELAY_MS = 60        # slider: redraw after this pause (smooth dragging)
DECIMALS = 4                # number fields of the parameters

METHOD_TEXT = {
    RUN: "as in the run",
    "area": "area – every pixel",
    "centroid": "centroid",
    "max": "max",
    "mean": "mean over the pore",
}
assert set(METHOD_TEXT) == {RUN, *METHODS}


class Canvas(FigureCanvasQTAgg):
    def __init__(self, sample, config):
        with matplotlib.rc_context({**STYLE, "font.size": config["plot"]["font_size"]}):
            super().__init__(Figure())
            self.plot = SamplePlot(self.figure, sample, config["plot"])
        self.setMinimumSize(1, 1)                   # width follows the window (no horizontal scrolling)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.font_size = config["plot"]["font_size"]
        self.drawn = None                           # (k, λ, method) of the last drawing

    def show_parameters(self, k: float, lam: float, method: str) -> None:
        if self.drawn == (k, lam, method):
            return
        with matplotlib.rc_context({**STYLE, "font.size": self.font_size}):
            self.plot.set_parameters(k, lam, method)
            self.draw()
        self.drawn = (k, lam, method)

    def save(self, path: Path, k: float, lam: float, method: str, dpi: float) -> None:
        """The plot at k, λ and method as PNG (same layout as on the screen, scaled by dpi)."""
        self.show_parameters(k, lam, method)
        with matplotlib.rc_context({**STYLE, "font.size": self.font_size}):
            self.figure.savefig(path, dpi=dpi)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.drawn = None                         # number placement depends on the size


class FitCanvas(FigureCanvasQTAgg):
    """The fit panel (fitplot.FitPlot)."""

    def __init__(self, config, fitter):
        self.font_size = config["plot"]["font_size"]
        with matplotlib.rc_context({**STYLE, "font.size": self.font_size}):
            super().__init__(Figure(layout="constrained"))
            self.plot = FitPlot(self.figure, fitter)
        self.setMinimumSize(1, 1)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.setFixedHeight(config["fit"]["panel_height_px"])
        self.drawn = None

    def show_fit(self, fit, k: float, lam: float, chosen: int) -> None:
        if self.drawn == (id(fit), k, lam, chosen):
            return
        with matplotlib.rc_context({**STYLE, "font.size": self.font_size}):
            self.plot.show(fit, k, lam, chosen)
            self.draw()
        self.drawn = (id(fit), k, lam, chosen)

    def save(self, path: Path, fit, k: float, lam: float, chosen: int, dpi: float) -> None:
        self.show_fit(fit, k, lam, chosen)
        with matplotlib.rc_context({**STYLE, "font.size": self.font_size}):
            self.figure.savefig(path, dpi=dpi)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.drawn = None


class ParameterControl(QWidget):
    """Slider + number field of one parameter. The value is the number field; the slider covers the
    range evenly (a logarithmic parameter evenly in log10). Starts at weibull.<name>.fixed if set
    (the fit holds it there; the slider still moves, to look at other values)."""

    def __init__(self, parameter: Parameter, steps: int, changed):
        super().__init__()
        self.parameter, self.steps, self.changed = parameter, steps, changed
        self.lo, self.hi = parameter.to_unit(parameter.min), parameter.to_unit(parameter.max)
        title = QLabel(parameter.name)
        title.setStyleSheet("font-size: 16pt; font-weight: bold;")
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(0, steps)
        self.slider.setPageStep(max(1, steps // 20))
        self.spin = QDoubleSpinBox()
        # decimals: DECIMALS, more if the range starts lower (min 0.0001 -> still 3 significant digits)
        self.spin.setDecimals(max(DECIMALS, 3 - math.floor(math.log10(parameter.min))))
        self.spin.setRange(parameter.min, parameter.max)
        self.spin.setStepType(QAbstractSpinBox.AdaptiveDecimalStepType)
        self.spin.setMinimumWidth(90)
        tip = f"{parameter.name}: {parameter.min:g} .. {parameter.max:g}" + (" (log)" if parameter.log else "")
        if not parameter.free:
            tip += f"; fixed at {parameter.fixed:g} in config.yaml (the fit holds it there)"
            title.setText(f"{parameter.name} (fixed)")
        for widget in (title, self.slider, self.spin):
            widget.setToolTip(tip)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(title)
        layout.addWidget(self.slider, 1)
        layout.addWidget(self.spin)
        self.slider.valueChanged.connect(self._slider_moved)
        self.spin.valueChanged.connect(self._spin_changed)
        self.set_value(parameter.start if parameter.free else parameter.fixed)

    @property
    def value(self) -> float:
        return self.spin.value()

    def set_value(self, value: float) -> None:
        self.spin.setValue(value)
        self._spin_changed(self.spin.value())

    def _slider_moved(self, position: int) -> None:
        value = self.parameter.from_unit(self.lo + position / self.steps * (self.hi - self.lo))
        self.spin.blockSignals(True)
        self.spin.setValue(value)
        self.spin.blockSignals(False)
        self.changed()

    def _spin_changed(self, value: float) -> None:
        self.slider.blockSignals(True)
        self.slider.setValue(round((self.parameter.to_unit(value) - self.lo) / (self.hi - self.lo) * self.steps))
        self.slider.blockSignals(False)
        self.changed()


class Window(QMainWindow):
    def __init__(self, samples, config):
        super().__init__()
        self.setWindowTitle("q fitter – Weibull W(σ)")
        self.samples, self.output, self.plot_config = samples, config["output"], config["plot"]
        self.fitter = Fitter(samples, config)
        self.bins = int(config["fit"]["bins"])
        self.timer = QTimer(self, singleShot=True, interval=REDRAW_DELAY_MS)
        self.timer.timeout.connect(self.redraw_visible)
        steps = int(config["weibull"]["slider_steps"])
        self.controls = {name: ParameterControl(p, steps, self.timer.start)
                         for name, p in config["parameters"].items()}

        self.method = QComboBox()
        for method, text in METHOD_TEXT.items():
            self.method.addItem(text, method)
        self.method.setCurrentIndex(self.method.findData(config["stress"]["pore_stress"]))
        self.method.setToolTip("How the stress of a pore is taken (for all IDs)")
        self.jump = QComboBox()
        self.jump.addItems([s.id for s in samples])
        self.jump.setMinimumWidth(120)
        self.show_fit = QPushButton("Fit")
        self.show_fit.setCheckable(True)
        self.show_fit.setChecked(True)
        self.show_fit.setToolTip("Fit of k, λ to the measured crack curves (fit.target / fit.curves in config.yaml, FIT.md)")
        self.curve = QComboBox()
        for curve in self.fitter.curves:
            self.curve.addItem(curve.name)
        self.curve.setToolTip("Curve whose fitted k, λ the button sets and whose RMS map is shown")
        self.curve.setVisible(len(self.fitter.curves) > 1)
        self.to_fit = QPushButton("→ fit")
        self.to_fit.setToolTip("Controls to the fitted k, λ of the curve")
        self.to_fit.setEnabled(bool(self.fitter.curves))
        self.save_button = QPushButton("Save plots")
        self.save_button.setToolTip("All plots as shown (current k, λ and pore stress) as PNG to "
                                    f"{config['output']['plots_dir']} (config.yaml output)")
        self.without_ids = QCheckBox("without IDs")
        self.without_ids.setToolTip("Save plots without the plots of the IDs (sections): only fit.png, "
                                    "fit_curves.xlsx and the distribution PNGs")

        bar = QHBoxLayout()
        for control in self.controls.values():
            bar.addWidget(control, 1)
            bar.addSpacing(16)
        bar.addWidget(QLabel("Pore stress"))
        bar.addWidget(self.method)
        bar.addSpacing(16)
        bar.addWidget(QLabel("Go to ID"))
        bar.addWidget(self.jump)
        bar.addSpacing(16)
        bar.addWidget(self.show_fit)
        bar.addWidget(self.curve)
        bar.addWidget(self.to_fit)
        bar.addSpacing(16)
        bar.addWidget(self.save_button)
        bar.addWidget(self.without_ids)
        top = QWidget()
        top.setLayout(bar)

        self.canvases, self.headers = [], {}
        content = QWidget()
        column = QVBoxLayout(content)
        column.setSpacing(6)
        for sample in samples:
            header = QLabel(_header(sample))
            header.setTextFormat(Qt.RichText)
            header.setWordWrap(True)                # a long header must not widen the plots (cut off right)
            header.setMinimumWidth(1)
            header.setStyleSheet("font-size: 13pt; padding: 8px 4px 2px 4px; border-top: 2px solid #495057;")
            column.addWidget(header)
            self.headers[sample.id] = header
            canvas = Canvas(sample, config)
            column.addWidget(canvas)
            self.canvases.append(canvas)
        if not samples:
            column.addWidget(QLabel("No <ID>_results folders found in input.pores_dir (config.yaml)."))
        column.addStretch(1)
        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.scroll.setWidget(content)
        self.content = content

        central = QWidget()
        layout = QVBoxLayout(central)
        layout.setContentsMargins(6, 6, 6, 6)
        self.fit_canvas = FitCanvas(config, self.fitter)
        layout.addWidget(top)
        layout.addWidget(self.fit_canvas)
        layout.addWidget(self.scroll, 1)
        self.setCentralWidget(central)

        self.method.currentIndexChanged.connect(lambda _: self.redraw_visible())
        self.curve.currentIndexChanged.connect(lambda _: self.redraw_visible())
        self.show_fit.toggled.connect(self._toggle_fit)
        self.to_fit.clicked.connect(self._to_fit)
        self.save_button.clicked.connect(self._save)
        self.scroll.verticalScrollBar().valueChanged.connect(lambda _: self.timer.start())
        self.jump.activated.connect(lambda i: self.scroll.verticalScrollBar().setValue(
            self.headers[self.jump.itemText(i)].y()))
        self.resize(1600, 1000)
        self.timer.start()

    @property
    def parameters(self) -> tuple[float, float]:
        return self.controls["k"].value, self.controls["lambda"].value

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.timer.start()

    def _fit(self):
        """The fit for the selected pore stress method (computed once per method, wait cursor)."""
        method = self.method.currentData()
        if not self.fitter.cached(method):
            QApplication.setOverrideCursor(Qt.WaitCursor)
            try:
                self.fitter.fit(method)
            finally:
                QApplication.restoreOverrideCursor()
        return self.fitter.fit(method)

    def _toggle_fit(self, shown: bool) -> None:
        self.fit_canvas.setVisible(shown)
        self.timer.start()

    def _to_fit(self) -> None:
        fit = self._fit()
        i = self.curve.currentIndex()
        if fit.ok and 0 <= i < len(fit.results):
            result = fit.results[i]
            for name, control in self.controls.items():     # a fixed one to its fixed value (as fitted)
                if math.isfinite(result.value(name)):
                    control.set_value(result.value(name))

    def _save(self) -> None:
        """Every plot at the current k, λ and pore stress to <plots_dir>/k<k>_lambda<λ>_<method>/: <ID>.png
        per ID, fit.png, fit_curves.xlsx (the compared distributions, Fitter.tables) and
        distribution_model / _cracks / _both.png (distplot; at the fitted k, λ) and distribution_sliders.png
        (at the current k, λ) if there are curves. "without IDs" checked: no <ID>.png."""
        (k, lam), method = self.parameters, self.method.currentData()
        folder = resolve(self.output["plots_dir"]) / f"k{k:.4g}_lambda{lam:.4g}_{method}"
        dpi = float(self.output["dpi"])
        with_ids = not self.without_ids.isChecked()
        self._fit_heights()
        QApplication.setOverrideCursor(Qt.WaitCursor)
        written = 0
        try:
            folder.mkdir(parents=True, exist_ok=True)
            if with_ids:
                for sample, canvas in zip(self.samples, self.canvases):
                    canvas.save(folder / f"{sample.id}.png", k, lam, method, dpi)
                    written += 1
            if self.fitter.curves:
                fit = self._fit()
                self.fit_canvas.save(folder / "fit.png", fit, k, lam, self.curve.currentIndex(), dpi)
                write_tables(folder / "fit_curves.xlsx", self.fitter.tables(fit, (k, lam)))
                written += 1 + len(save_distributions(self.fitter, fit, self.bins,
                                                      lambda kind: folder / f"distribution_{kind}.png", dpi, (k, lam)))
        except OSError as error:
            QApplication.restoreOverrideCursor()
            QMessageBox.warning(self, "Save plots", f"could not write to {folder}:\n{error}")
            return
        QApplication.restoreOverrideCursor()
        QMessageBox.information(self, "Save plots", f"{written} plots written to\n{folder}"
                                + ("" if with_ids else " (without the IDs)"))

    def _fit_heights(self) -> None:
        """Plot heights from the width of the plots and the visible height (checked before every
        redraw: the size is only final once the window is laid out)."""
        margins = self.content.layout().contentsMargins()
        width = self.scroll.viewport().width() - margins.left() - margins.right()
        size = (width, self.scroll.viewport().height())
        if size == getattr(self, "_fitted_size", None):
            return
        self._fitted_size = size
        plot = self.plot_config
        max_height = max(plot["min_height_px"], plot["max_height_ratio"] * size[1])
        for canvas in self.canvases:
            canvas.setFixedHeight(canvas.plot.height_for(width, max_height, plot["min_height_px"]))
        self.content.layout().activate()                # positions are needed right away

    def redraw_visible(self):
        """Redraw the plots in view for the current k, λ and pore stress method."""
        if not hasattr(self, "scroll"):                 # a control fired while the window is built
            return
        self._fit_heights()
        top = self.scroll.verticalScrollBar().value()
        bottom = top + self.scroll.viewport().height()
        (k, lam), method = self.parameters, self.method.currentData()
        if self.fit_canvas.isVisible():
            self.fit_canvas.show_fit(self._fit(), k, lam, self.curve.currentIndex())
        for canvas in self.canvases:
            y = canvas.mapTo(self.content, QPoint(0, 0)).y()
            if y < bottom and y + canvas.height() > top:
                canvas.show_parameters(k, lam, method)


def _header(sample) -> str:
    ok = [image for image in sample.images if image.ok]
    if sample.pore_results:
        text = f"<b>{sample.id}</b> &nbsp; {len(sample.images)} sections ({len(ok)} with stress"
        text += ": " + ", ".join(f"<b style='color:{section_color(k)}'>{section_letter(k)}</b> {image.name}"
                                 for k, image in enumerate(ok)) + ")" if ok else ")"
    else:
        text = (f"<b>{sample.id}</b> &nbsp; <span style='color:#d9480f'>no pore results – only its cracks "
                f"(used in the fit)</span>")
    if sample.crack_file is None:
        text += " &nbsp; · &nbsp; <span style='color:#868e96'>no crack file</span>"
    else:
        cracks = ", ".join(f"{c.label} (ξ {c.xi:.2f}, ζ {c.zeta:.2f})" for c in sample.cracks) or "none"
        text += f" &nbsp; · &nbsp; cracks: {cracks} &nbsp; <span style='color:#868e96'>{sample.crack_file.name}</span>"
    if sample.crack_note:
        text += f" &nbsp; <span style='color:#d9480f'>{sample.crack_note}</span>"
    for image in sample.images:
        if not image.ok:
            text += f"<br><span style='color:#868e96; font-size:10pt'>{image.name}: {image.note}</span>"
        elif image.warning:
            text += f"<br><span style='color:#d9480f; font-size:10pt'>{image.name}: {image.warning}</span>"
    return text
