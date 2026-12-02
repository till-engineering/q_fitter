"""Plots of the stability analysis (stability_main.py).

runs        per curve and free parameter: the value of every run over its rank (runs sorted by the
            value = column rank_<parameter> of the Excel), mean and median; with two free parameters
            also k against λ of every run (shows whether they move together)
influence   per curve one figure, Paretos of the change of every free parameter when one ID (left)
            or one pore (right) is left out: bars |Δ| largest first (colour = direction), line =
            cumulative share of Σ|Δ| of all IDs / all tested pores
"""

import matplotlib
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

from .plot import STYLE

RUN_COLOR, ALL_COLOR = "#1c7ed6", "#c2255c"
UP, DOWN, CUMULATIVE = "#c2255c", "#1c7ed6", "#212529"
MIN_WIDTH, MAX_WIDTH = 5.5, 12.0        # inches per panel of the runs plot
PLOT_MARGIN, WIDTH_PER_RUN = 2.0, 0.01
WIDTH_PER_BAR = 0.28                    # inches per bar of an influence Pareto


def add_ranks(table: pd.DataFrame, names: list[str]) -> pd.DataFrame:
    """Column rank_<parameter> per curve (1 = smallest value) – x of the runs plot."""
    table = table.copy()
    for name in names:
        table.insert(1, f"rank_{name}", table.groupby("curve")[name].rank(method="first"))
    return table


def plot_runs(table: pd.DataFrame, summary: pd.DataFrame, names: list[str], title: str, path,
              log: tuple[str, ...] = ()) -> None:
    """log: parameters drawn on a log axis (weibull.<name>.log)."""
    curves = list(dict.fromkeys(summary["curve"]))
    runs = int(table["no"].max()) if len(table) else 0
    columns = len(names) + (1 if len(names) == 2 else 0)
    width = min(MAX_WIDTH, max(MIN_WIDTH, PLOT_MARGIN + WIDTH_PER_RUN * runs)) * max(1, columns)
    size = 18 if runs <= 100 else 8 if runs <= 500 else 3
    with matplotlib.rc_context(STYLE):
        figure = Figure(figsize=(width, 4.0 * len(curves)), layout="constrained")
        axes = figure.subplots(len(curves), columns, squeeze=False)
        for row, curve in enumerate(curves):
            own = table[table["curve"] == curve]
            for col, name in enumerate(names):
                ax = axes[row, col]
                info = summary[(summary["curve"] == curve) & (summary["parameter"] == name)].iloc[0]
                values = own.dropna(subset=[name])
                ax.scatter(values[f"rank_{name}"], values[name], s=size, color=RUN_COLOR, linewidths=0,
                           label=f"{name} of the run")
                if not len(values):                     # no run gave a fit (e.g. no cracks drawn)
                    ax.text(0.5, 0.5, "no run gave a fit", ha="center", va="center", transform=ax.transAxes)
                    continue
                ax.axhline(info["mean"], color="black", linewidth=0.6, label=f"mean {info['mean']:.3g}")
                ax.axhline(info["median"], color=ALL_COLOR, linewidth=0.6, linestyle="--",
                           label=f"median {info['median']:.3g}")
                ax.set_title(f"{curve}\nall data {name} = {info['all_data']:.3g}, std of the runs {info['std']:.3g}",
                             loc="left", fontsize="medium")
                ax.set_xlabel(f"rank (runs sorted by {name}) = rank_{name} in the Excel")
                ax.set_ylabel(f"fitted {name}")
                ax.set_yscale("log" if name in log else "linear")
                ax.set_xlim(0.5, max(runs, 1) + 0.5)
                ax.xaxis.set_major_locator(MaxNLocator(nbins=10, integer=True))
                ax.grid(axis="x", color="#dee2e6", linewidth=0.5)
                ax.legend(fontsize="small", loc="upper left")
            if len(names) == 2:
                ax = axes[row, 2]
                ax.scatter(own[names[0]], own[names[1]], s=size, color=RUN_COLOR, linewidths=0, label="runs")
                full = summary[summary["curve"] == curve].set_index("parameter")["all_data"]
                ax.plot(full[names[0]], full[names[1]], "X", color=ALL_COLOR, markersize=9, label="all data")
                ax.set_xlabel(f"fitted {names[0]}")
                ax.set_ylabel(f"fitted {names[1]}")
                ax.set_xscale("log" if names[0] in log else "linear")
                ax.set_yscale("log" if names[1] in log else "linear")
                ax.set_title(f"{curve}\n{names[0]} against {names[1]} (do they move together?)", loc="left",
                             fontsize="medium")
                ax.legend(fontsize="small", loc="best")
        figure.suptitle(title, x=0.01, ha="left", fontsize="medium")
        figure.savefig(path, dpi=150)


def plot_influence(ids: pd.DataFrame, pores: pd.DataFrame, curve: str, names: list[str], full: dict,
                   top: int, title: str, path) -> None:
    """Paretos of the influence of the IDs (left) and pores (right) on every free parameter (rows)."""
    ids = ids[ids["curve"] == curve] if len(ids) else ids
    pores = pores[pores["curve"] == curve] if len(pores) else pores
    shown = max(min(top, len(ids)), min(top, len(pores)), 1)
    width = max(8.0, 2 * (1.5 + WIDTH_PER_BAR * shown))
    with matplotlib.rc_context(STYLE):
        figure = Figure(figsize=(width, 4.6 * len(names)), layout="constrained")
        axes = figure.subplots(len(names), 2, squeeze=False)
        for row, name in enumerate(names):
            _pareto(axes[row, 0], ids, name, lambda r: str(r["id"]), top,
                    f"IDs: Δ{name} when the ID is left out (all data: {name} = {full[name]:.3g})")
            _pareto(axes[row, 1], pores, name, lambda r: f"{r['image']} #{r['pore']}", top,
                    f"pores: Δ{name} when the pore is left out ({len(pores)} largest tested)")
        figure.suptitle(title, x=0.01, ha="left", fontsize="medium")
        handles = [Patch(color=UP, label="parameter rises without it"),
                   Patch(color=DOWN, label="parameter falls without it"),
                   Line2D([], [], color=CUMULATIVE, marker="o", markersize=3, label="cumulative share (right axis)")]
        figure.legend(handles=handles, loc="outside upper right", ncols=3, fontsize="small")
        figure.savefig(path, dpi=150)


def _pareto(ax, table: pd.DataFrame, name: str, label, top: int, title: str) -> None:
    ax.set_title(title, loc="left", fontsize="medium")
    column = f"d{name}"
    if not len(table) or table[column].abs().sum() == 0 or not np.isfinite(table[column]).any():
        ax.text(0.5, 0.5, "nothing tested" if not len(table) else "no change", ha="center", va="center",
                transform=ax.transAxes, color="#868e96")
        ax.set_xticks([])
        return
    table = table.dropna(subset=[column])
    order = table[column].abs().sort_values(ascending=False).index
    ranked = table.loc[order]
    change = ranked[column].to_numpy()
    size = np.abs(change)
    cumulative = 100 * np.cumsum(size) / size.sum()
    shown = ranked.iloc[:top]
    x = np.arange(len(shown))
    ax.bar(x, size[:top], color=np.where(change[:top] > 0, UP, DOWN), width=0.8)
    ax.set_xticks(x, [label(r) for _, r in shown.iterrows()], rotation=90, fontsize="small")
    ax.set_xlim(-0.6, len(shown) - 0.4)
    ax.set_ylabel(f"|Δ{name}|")
    ax.tick_params(axis="x", which="both", top=False)
    ax.tick_params(axis="y", which="both", right=False)
    line = ax.twinx()
    line.plot(x, cumulative[:top], "o-", color=CUMULATIVE, markersize=3, linewidth=1.1)
    line.set_ylim(0, 105)
    line.set_ylabel("cumulative share of Σ|Δ| (%)")
