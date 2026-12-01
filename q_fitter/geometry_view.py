"""Window of the geometry check (geometry_main.py): tables of the frames and cracks, the plots,
"Save report" writes <output_dir>/all_ids.png, <ID>.png and geometry_check.xlsx.

All plots in µm with the coordinate systems (sample frames) laid on top of each other: every frame
starts at the same origin (x = 0 left edge, z = 0 inner surface), so its right edge lies at its
length and its top edge (outer surface) at its thickness.

all IDs  left: the frames of all IDs (colour = ID); right: how much the crack samples (fracture
         surfaces) differ from the pore samples (sections): median of the crack frames minus median
         of the pore frames, for the top edge (thickness) and the right edge (length)
per ID   left: the frames of the ID with the outline of the sample (roi_mask.tif) and the crack
         origins on their fracture surface; right: the same for the ID

Frames without scale or with a
wildly wrong scale (more than OFF_SCALE times off the median) cannot be drawn in µm: named in the
legend / title, left out.
"""

import math

import matplotlib
import numpy as np
import pandas as pd
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (QHBoxLayout, QLabel, QMainWindow, QMessageBox, QPushButton, QScrollArea,
                               QSizePolicy, QTableWidget, QTableWidgetItem, QTabWidget, QVBoxLayout, QWidget)

from .config import resolve
from .geometry import FRACTURE, OFF_SCALE, SECTION, Frame, IdGeometry, crack_table, frame_table
from .plot import STYLE, section_color, section_letter

FRACTURE_COLORS = ("#e03131", "#f08c00", "#c2255c", "#862e9c")
CRACK = "#00b8d4"
BAD = QColor("#ffe3e3")
EDGES = (("top edge (thickness)", lambda f: f.thickness_um), ("right edge (length)", lambda f: f.length_um))
COMPARE_COLOR = "#1c7ed6"
MIN_SPAN_UM = 10.0          # comparison axis at least ± this


def frame_labels(geometry: IdGeometry) -> list[tuple[str, str]]:
    """(short label, colour) of every frame: sections A, B, … as in the q fitter, fractures F1, F2, …"""
    labels = [(section_letter(k), section_color(k)) for k in range(len(geometry.sections))]
    labels += [(f"F{k + 1}", FRACTURE_COLORS[k % len(FRACTURE_COLORS)]) for k in range(len(geometry.fractures))]
    return labels


def medians(frames: list[Frame]) -> tuple[float, float]:
    """Median length and thickness (µm) over the frames with scale."""
    def med(values):
        values = [v for v in values if np.isfinite(v)]
        return float(np.median(values)) if values else math.nan
    return med(f.length_um for f in frames), med(f.thickness_um for f in frames)


def in_scale(frame: Frame, length: float, thickness: float) -> bool:
    """Frame with scale and not wildly off the median (wrong scale): can be drawn in µm."""
    if not np.isfinite(frame.pixel_size_um):
        return False
    ratios = (frame.length_um / length, frame.thickness_um / thickness)
    return all(1 / OFF_SCALE <= r <= OFF_SCALE for r in ratios)


def _linestyle(frame: Frame) -> str:
    return "--" if frame.source == FRACTURE else "-"


def _axes(figure: Figure):
    """Left the frames, right the comparison crack samples vs. pore samples."""
    frames_ax, compare = figure.subplots(1, 2, width_ratios=[1.3, 1.0])
    return frames_ax, compare


def _frames_axes(ax, frames: list[Frame], length: float, thickness: float, title: str) -> None:
    """Axes of the overlaid frames: common origin (dot), equal scale, median edges dotted."""
    shown = [f for f in frames if in_scale(f, length, thickness)]
    if shown:
        L = max(f.length_um for f in shown)
        T = max(f.thickness_um for f in shown)
        pad = 0.06 * max(L, T)
        ax.set_xlim(-pad, L + pad)
        ax.set_ylim(-pad, T + pad)
        ax.axvline(length, color="black", linewidth=0.8, linestyle=":")
        ax.axhline(thickness, color="black", linewidth=0.8, linestyle=":")
    else:
        ax.text(0.5, 0.5, "no frame with scale", ha="center", va="center", transform=ax.transAxes)
    ax.plot(0, 0, "o", color="black", markersize=5)
    ax.set_aspect("equal")
    ax.set_xlabel("x (µm) from the frame origin")
    ax.set_ylabel("z (µm), inner surface 0, outer on top")
    ax.set_title(title, loc="left")


def _compare(ax, frames: list[Frame], length: float, thickness: float) -> None:
    """How much the crack samples (fracture surfaces) differ from the pore samples (sections): per edge
    median of the crack frames minus median of the pore frames, in µm (and % of the pore median)."""
    shown = [f for f in frames if in_scale(f, length, thickness)]
    pores = [f for f in shown if f.source == SECTION]
    cracks = [f for f in shown if f.source == FRACTURE]
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(range(len(EDGES)), [name for name, _ in EDGES])
    ax.set_xlim(-0.6, len(EDGES) - 0.4)
    ax.set_ylabel("cracks − pores (µm)")
    ax.set_title(f"crack samples (n = {len(cracks)}) − pore samples (n = {len(pores)}), median", loc="left")
    if not pores or not cracks:
        ax.text(0.5, 0.5, f"no {'pore' if not pores else 'crack'} samples with scale – no comparison",
                ha="center", va="center", transform=ax.transAxes, color="#868e96")
        ax.set_ylim(-MIN_SPAN_UM, MIN_SPAN_UM)
        return
    for k, (_, edge) in enumerate(EDGES):
        pore = float(np.median([edge(f) for f in pores]))
        difference = float(np.median([edge(f) for f in cracks])) - pore
        ax.bar(k, difference, width=0.5, color=COMPARE_COLOR)
        ax.annotate(f"{difference:+.0f} µm ({100 * difference / pore:+.1f} %)", (k, difference),
                    xytext=(0, 4 if difference >= 0 else -4), textcoords="offset points", ha="center",
                    va="bottom" if difference >= 0 else "top")
    ax.margins(y=0.3)
    low, high = ax.get_ylim()
    ax.set_ylim(min(low, -MIN_SPAN_UM), max(high, MIN_SPAN_UM))


def draw_id(figure: Figure, geometry: IdGeometry, tolerance: float) -> None:
    """Frames of the ID on top of each other (common origin) + error of the top and the right edge."""
    frames_ax, compare = _axes(figure)
    frames, labels = geometry.frames, frame_labels(geometry)
    fractures = {f.image: f for f in geometry.fractures}
    length, thickness = medians(frames)

    for frame, (_, color) in zip(frames, labels):
        if not in_scale(frame, length, thickness):
            continue
        s = frame.pixel_size_um
        frames_ax.add_patch(Rectangle((0, 0), frame.length_um, frame.thickness_um, fill=False, color=color,
                                      linewidth=1.6, linestyle=_linestyle(frame)))
        if frame.outline is not None:
            frames_ax.fill(frame.outline[:, 0] * s, frame.outline[:, 1] * s, color=color, alpha=0.08, linewidth=0.8)
    for crack in geometry.cracks:
        fracture = fractures.get(crack.image) or (geometry.fractures[0] if geometry.fractures else None)
        if fracture is not None and in_scale(fracture, length, thickness):
            x, z = crack.xi * fracture.length_um, crack.zeta * fracture.thickness_um
            frames_ax.plot(x, z, "X", color=CRACK, markersize=9, markeredgecolor="black")
            frames_ax.annotate(crack.label, (x, z), xytext=(6, 4), textcoords="offset points", fontweight="bold")
    _frames_axes(frames_ax, frames, length, thickness, "frames on top of each other (µm)")

    _compare(compare, frames, length, thickness)

    handles = [Line2D([], [], color=c, linestyle=_linestyle(f), label=f"{label}  {f.image}"
                      + ("  (by hand)" if f.manual else "")
                      + ("" if in_scale(f, length, thickness) else "  (no / wrong scale: not drawn)"))
               for f, (label, c) in zip(frames, labels)]
    handles.append(Line2D([], [], marker="X", color=CRACK, markeredgecolor="black", linestyle="", label="crack origin"))
    handles.append(Line2D([], [], color="black", linewidth=0.8, linestyle=":", label="median edges"))
    figure.legend(handles=handles, fontsize="small", loc="outside lower left", ncols=min(4, len(handles)),
                  frameon=False)
    figure.suptitle(f"{geometry.id}:  median length {length:.4g} µm, thickness {thickness:.4g} µm  ·  "
                    f"sections solid, fracture surfaces dashed", x=0.01, ha="left", fontsize="large")


def draw_all(figure: Figure, geometries: list[IdGeometry], tolerance: float) -> None:
    """The frames of all IDs on top of each other (common origin, colour = ID) + error of the top and
    the right edge of every frame against the median of all frames."""
    frames_ax, compare = _axes(figure)
    every = [f for g in geometries for f in g.frames]
    length, thickness = medians(every)
    left_out = 0
    for k, geometry in enumerate(geometries):
        color = section_color(k)
        for frame in geometry.frames:
            if not in_scale(frame, length, thickness):
                left_out += 1
                continue
            frames_ax.add_patch(Rectangle((0, 0), frame.length_um, frame.thickness_um, fill=False, color=color,
                                          linewidth=1.2, linestyle=_linestyle(frame), alpha=0.85))
    title = "frames of all IDs on top of each other (µm)"
    if left_out:
        title += f" – {left_out} without / with wrong scale left out"
    _frames_axes(frames_ax, every, length, thickness, title)
    _compare(compare, every, length, thickness)

    handles = [Line2D([], [], color=section_color(k), label=g.id) for k, g in enumerate(geometries)]
    handles += [Line2D([], [], color="black", linestyle="-", label="section"),
                Line2D([], [], color="black", linestyle="--", label="fracture surface"),
                Line2D([], [], color="black", linewidth=0.8, linestyle=":", label="median edges")]
    figure.legend(handles=handles, fontsize="small", loc="outside lower left", ncols=min(8, len(handles)),
                  frameon=False)
    figure.suptitle(f"all IDs ({len(every)} frames):  median length {length:.4g} µm, thickness {thickness:.4g} µm",
                    x=0.01, ha="left", fontsize="large")


class PlotCanvas(FigureCanvasQTAgg):
    """One plot: draw(figure, data, tolerance) is draw_all (data: all IDs) or draw_id (data: one ID)."""

    def __init__(self, draw, data, config: dict):
        g = config["geometry"]
        with matplotlib.rc_context({**STYLE, "font.size": config["plot"]["font_size"]}):
            super().__init__(Figure(figsize=(15, g["plot_height_px"] / 100), layout="constrained"))
            draw(self.figure, data, g["tolerance_percent"])
        self.setMinimumSize(1, 1)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.setFixedHeight(g["plot_height_px"])


class GeometryWindow(QMainWindow):
    def __init__(self, geometries: list[IdGeometry], config: dict):
        super().__init__()
        self.setWindowTitle("q fitter – geometry check")
        self.geometries, self.config = geometries, config
        g = config["geometry"]
        self.frames = frame_table(geometries, g["tolerance_percent"], g["wedge_max_deg"])
        self.cracks = crack_table(geometries)

        bad = int((self.frames["check"] != "ok").sum()) if len(self.frames) else 0
        summary = QLabel(f"{len(geometries)} IDs, {len(self.frames)} frames, {bad} conspicuous "
                         f"(tolerance ±{g['tolerance_percent']:g} %, wedge > {g['wedge_max_deg']:g}°)")
        summary.setStyleSheet("font-size: 12pt;")
        save = QPushButton("Save report")
        save.clicked.connect(self.save)
        bar = QHBoxLayout()
        bar.addWidget(summary, 1)
        bar.addWidget(save)

        tabs = QTabWidget()
        plots = QWidget()
        column = QVBoxLayout(plots)
        everything = PlotCanvas(draw_all, geometries, config)
        self.canvases = [("all_ids", everything)]
        column.addWidget(everything)
        for geometry in geometries:
            canvas = PlotCanvas(draw_id, geometry, config)
            self.canvases.append((geometry.id, canvas))
            if geometry.missing:
                note = QLabel("<br>".join(f"{geometry.id} – {m}" for m in geometry.missing))
                note.setStyleSheet("color: #868e96;")
                note.setWordWrap(True)
                column.addWidget(note)
            column.addWidget(canvas)
        column.addStretch(1)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        scroll.setWidget(plots)
        tabs.addTab(scroll, "Plots")
        tabs.addTab(self._table(self.frames, bad_column="check"), "Frames")
        tabs.addTab(self._table(self.cracks), "Cracks (error of the relative position)")

        central = QWidget()
        layout = QVBoxLayout(central)
        layout.addLayout(bar)
        layout.addWidget(tabs, 1)
        self.setCentralWidget(central)
        self.resize(1500, 950)

    def _table(self, table, bad_column=None) -> QTableWidget:
        widget = QTableWidget(len(table), len(table.columns))
        widget.setHorizontalHeaderLabels([str(c) for c in table.columns])
        for r, row in enumerate(table.itertuples(index=False)):
            bad = bad_column is not None and getattr(row, bad_column) != "ok"
            for c, value in enumerate(row):
                text = f"{value:.4g}" if isinstance(value, float) else str(value)
                item = QTableWidgetItem("" if text == "nan" else text)
                if bad:
                    item.setBackground(BAD)
                widget.setItem(r, c, item)
        widget.resizeColumnsToContents()
        return widget

    def save(self) -> None:
        folder = resolve(self.config["geometry"]["output_dir"])
        folder.mkdir(parents=True, exist_ok=True)
        try:
            with pd.ExcelWriter(folder / "geometry_check.xlsx", engine="openpyxl") as writer:
                self.frames.to_excel(writer, sheet_name="Frames", index=False)
                self.cracks.to_excel(writer, sheet_name="Cracks", index=False)
        except PermissionError:
            QMessageBox.warning(self, "Save report", f"{folder / 'geometry_check.xlsx'} is open in another program.")
            return
        for name, canvas in self.canvases:
            canvas.figure.savefig(folder / f"{name}.png", dpi=130)
        QMessageBox.information(self, "Save report", f"written to {folder}")
