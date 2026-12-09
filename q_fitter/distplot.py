"""The two distributions that the fit compares (FIT.md), as PNGs: the model alone, the cracks alone and
both together (model at the fitted k, λ), and from the window also the cracks with the model at the k, λ
of the sliders (and the fitted one for comparison); all with the same axes so they can be laid side by side.

left    cumulated share over σ in [sigma_min, sigma_top] – what is fitted: the crack origins of the input
        (grey steps; with fit.target = formula the curves of fit.curves, dashed) and the model F(σ) at the
        fitted k, λ of every curve; "sliders": the model at the sliders in black
right   share per σ class (fit.bins classes over the same range): the cracks as grey bars, a formula curve
        dashed, the model as a line in the colour of its curve – where the cracks lie and where the
        model puts them
"""

import matplotlib
import numpy as np
from matplotlib.figure import Figure

from .config import CRACKS as CRACK_TARGET
from .fit import Fit, Fitter
from .fitplot import CRACKS, SLIDER, curve_color
from .plot import STYLE

KINDS = {"model": "model", "cracks": "cracks", "both": "cracks and model",      # file suffix -> what is shown
         "sliders": "cracks and model at the sliders (fitted model for comparison)"}
FIGSIZE = (12.0, 4.6)       # inches


def save_distributions(fitter: Fitter, fit: Fit, bins: int, path_of, dpi: float,
                       sliders: tuple[float, float] | None = None) -> list:
    """One PNG per entry of KINDS at path_of(kind) – "sliders" only with sliders = (k, λ); returns the
    paths written (none without a fit)."""
    if not fit.ok:
        return []
    kinds = [kind for kind in KINDS if kind != "sliders" or sliders is not None]
    edges = np.linspace(fitter.sigma_min, fitter.sigma_top, int(bins) + 1)
    models = [(i, r, fitter.model(fit.method, r.k, r.lam)) for i, r in enumerate(fit.results) if np.isfinite(r.k)]
    measured = [(i, r) for i, r in enumerate(fit.results) if r.curve.kind != CRACK_TARGET]
    sigma = np.sort(fitter.crack_sigma)
    crack_share = np.histogram(sigma, edges)[0] / len(sigma) * 100 if len(sigma) else np.zeros(len(edges) - 1)
    model_share = {i: _shares(fitter.grid, f, edges) for i, _, f in models}
    curve_share = {i: _shares(fitter.grid, r.curve.values, edges) for i, r in measured}
    shares = [crack_share, *model_share.values(), *curve_share.values()]
    if sliders is not None:
        slider_model = fitter.model(fit.method, *sliders)
        slider_share = _shares(fitter.grid, slider_model, edges)
        shares.append(slider_share)
        slider_rms = "; ".join(f"{r.curve.name}: RMS {np.sqrt(np.mean((slider_model - r.curve.values) ** 2)) * 100:.2f} %"
                               for r in fit.results)
    top = max(s.max(initial=0) for s in shares)

    head = (f"pore stress {fit.method}  ·  weight of the IDs {fitter.weight}  ·  σ {fitter.sigma_min:g} … "
            f"{fitter.sigma_top:.3g}  ·  {len(sigma)} cracks in the range")
    fits = "; ".join(f"{r.curve.name}: k = {r.k:.4g}, λ = {r.lam:.4g}, RMS {r.rms * 100:.2f} %" for _, r, _ in models)
    paths = []
    for kind in kinds:
        what = KINDS[kind]
        show_model, show_cracks = kind != "cracks", kind != "model"
        with matplotlib.rc_context(STYLE):
            figure = Figure(figsize=FIGSIZE, layout="constrained")
            cumulated, density = figure.subplots(1, 2)
            if show_cracks:
                if len(sigma):
                    fitted = fitter.target == CRACK_TARGET
                    label = f"cracks (n = {len(sigma)})" + ("" if fitted else ", not fitted")
                    cumulated.step(np.concatenate([[fitter.sigma_min], sigma, [fitter.sigma_top]]),
                                   np.concatenate([[0], np.arange(1, len(sigma) + 1) / len(sigma), [1]]) * 100,
                                   where="post", color=CRACKS, linewidth=2.2 if fitted else 1.0, label=label)
                    density.bar(edges[:-1], crack_share, width=np.diff(edges), align="edge", color=CRACKS,
                                edgecolor="white", linewidth=1.5, label=label)
                for i, result in measured:
                    cumulated.plot(fitter.grid, result.curve.values * 100, "--", color=curve_color(i),
                                   linewidth=2.2, label=result.curve.name)
                    density.stairs(curve_share[i], edges, color=curve_color(i), linestyle="--", linewidth=2.2,
                                   label=result.curve.name)
            if show_model:
                for i, result, model in models:
                    label = f"model k = {result.k:.3g}, λ = {result.lam:.3g}"
                    cumulated.plot(fitter.grid, model * 100, color=curve_color(i), linewidth=1.6, label=label)
                    density.stairs(model_share[i], edges, color=curve_color(i), linewidth=1.6, label=label)
            if kind == "sliders":
                label = f"model k = {sliders[0]:.3g}, λ = {sliders[1]:.3g} (sliders)"
                cumulated.plot(fitter.grid, slider_model * 100, color=SLIDER, linewidth=1.8, label=label)
                density.stairs(slider_share, edges, color=SLIDER, linewidth=1.8, label=label)
            cumulated.set_xlim(fitter.sigma_min, fitter.sigma_top)
            cumulated.set_ylim(0, 102)
            cumulated.set_xlabel("relative stress σ")
            cumulated.set_ylabel("cumulated share (%)")
            cumulated.set_title("cumulated – what is fitted", loc="left", fontsize="medium")
            density.set_xlim(fitter.sigma_min, fitter.sigma_top)
            density.set_ylim(0, top * 1.08 if top > 0 else 1)
            density.set_xlabel("relative stress σ")
            density.set_ylabel(f"share per σ class (%), {len(edges) - 1} classes")
            density.set_title("distribution over σ", loc="left", fontsize="medium")
            for ax in (cumulated, density):
                if ax.get_legend_handles_labels()[0]:
                    ax.legend(loc="upper left", fontsize="small")
            title = f"distribution of the {what}\n{head}" + (f"\nfitted: {fits}" if show_model and fits else "")
            if kind == "sliders":
                title += f"\nsliders k = {sliders[0]:.4g}, λ = {sliders[1]:.4g}: {slider_rms}"
            figure.suptitle(title, x=0.01, ha="left", fontsize="medium")
            path = path_of(kind)
            figure.savefig(path, dpi=dpi)
            paths.append(path)
    return paths


def _shares(grid: np.ndarray, cumulated: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """Share (%) of a cumulated curve (0..1 on the grid) in every class between the edges."""
    return np.diff(np.interp(edges, grid, cumulated)) * 100
