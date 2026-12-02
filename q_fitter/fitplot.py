"""The fit panel (FIT.md).

left   cumulated share over σ in [sigma_min, sigma_top]: every measured curve (dashed, thick), the
       model at its fitted k, λ (same colour, thin), the model at k, λ of the sliders (black) and the
       crack origins of the input (grey steps; fitted with fit.target = cracks, else only shown)
right  RMS distance over the free parameters for the chosen curve: with two a map over (k, λ) with
       contours at 1.1 / 1.5 / 2 × the minimum (a long valley = the parameters replace each other),
       with one a line; fitted point(s) marked, slider position black
"""

import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.figure import Figure

from .config import CRACKS as CRACK_TARGET
from .fit import Fit, Fitter

CURVE_COLORS = ("#d9480f", "#0f6d8c", "#2b8a3e", "#7048e8", "#c2255c", "#e67700")
SLIDER = "#212529"
CRACKS = "#868e96"
CONTOURS = (1.1, 1.5, 2.0)          # RMS map: contour lines at these multiples of the minimum


def curve_color(i: int) -> str:
    return CURVE_COLORS[i % len(CURVE_COLORS)]


class FitPlot:
    def __init__(self, figure: Figure, fitter: Fitter):
        self.figure, self.fitter = figure, fitter
        self.curves_ax, self.rms_ax = figure.subplots(1, 2, width_ratios=(1.3, 1))
        self.colorbar = None

    def show(self, fit: Fit, k: float, lam: float, chosen: int) -> None:
        ax, rms = self.curves_ax, self.rms_ax
        if self.colorbar is not None:
            self.colorbar.remove()
            self.colorbar = None
        ax.clear()
        rms.clear()
        if not fit.ok:
            ax.text(0.5, 0.5, fit.note, ha="center", va="center", transform=ax.transAxes, color=CRACKS)
            rms.set_axis_off()
            return
        rms.set_axis_on()
        self._curves(ax, fit, k, lam)
        self._rms(rms, fit, k, lam, min(max(chosen, 0), len(fit.results) - 1))

    def _curves(self, ax, fit: Fit, k: float, lam: float) -> None:
        fitter, grid = self.fitter, self.fitter.grid
        if len(fitter.crack_sigma):
            sigma = np.sort(fitter.crack_sigma)
            fitted = fitter.target == CRACK_TARGET
            outside = fitter.crack_total - len(sigma)
            ax.step(np.concatenate([[fitter.sigma_min], sigma, [fitter.sigma_top]]),
                    np.concatenate([[0], np.arange(1, len(sigma) + 1) / len(sigma), [1]]) * 100, where="post",
                    color=CRACKS, linewidth=2.2 if fitted else 1.0,
                    label=f"cracks in input (n = {len(sigma)}"
                          + (f"; {outside} more outside the σ range, not used" if outside else "") + ")"
                          + (" – fitted" if fitted else ", not fitted"))
        for i, result in enumerate(fit.results):
            color = curve_color(i)
            if result.curve.kind != CRACK_TARGET:            # the crack steps are drawn above
                ax.plot(grid, result.curve.values * 100, "--", color=color, linewidth=2.2, label=result.curve.name)
            if np.isfinite(result.k):
                ax.plot(grid, fitter.model(fit.method, result.k, result.lam) * 100, color=color, linewidth=1.2,
                        label=f"model k = {result.k:.3g}, λ = {result.lam:.3g}")
        ax.plot(grid, fitter.model(fit.method, k, lam) * 100, color=SLIDER, linewidth=1.4,
                label=f"model k = {k:.3g}, λ = {lam:.3g} (sliders)")
        ax.set_xlim(fitter.sigma_min, fitter.sigma_top)
        ax.set_ylim(0, 102)
        ax.set_xlabel("relative stress σ")
        ax.set_ylabel("cumulated share (%)")
        title = f"measured curves and model F(σ)  ·  weight of the IDs: {fitter.weight}"
        if fitter.sigma_top < fitter.sigma_max:
            title += (f"  ·  compared up to σ = {fitter.sigma_top:.3f} (highest stress of the fields), "
                      "curves scaled to 100 % there")
        ax.set_title(title, loc="left", fontsize="medium")
        ax.legend(loc="upper left", fontsize="small")

    def _rms(self, ax, fit: Fit, k: float, lam: float, chosen: int) -> None:
        parameters, scan = self.fitter.parameters, fit.scan
        slider = {"k": k, "lambda": lam}
        lines = []
        for result in fit.results:
            text = f"{result.curve.name}: k = {result.k:.4g}, λ = {result.lam:.4g}, RMS {result.rms * 100:.2f} %"
            if result.at_limit:
                text += f"  ({', '.join(result.at_limit)} at the edge of its range!)"
            if result.undetermined:
                text += f"  ({', '.join(result.undetermined)} not determined by the data!)"
            if result.curve.warning:
                text += f"  – {result.curve.warning}"
            lines.append(text)
        fixed = [f"{p.name} = {p.fixed:g}" for p in parameters.values() if not p.free]
        if fixed:
            lines.append("fixed (config.yaml): " + ", ".join(fixed))
        ax.set_title("\n".join(lines), loc="left", fontsize="small")
        if scan is None:
            ax.text(0.5, 0.5, "both parameters fixed – nothing fitted", ha="center", va="center",
                    transform=ax.transAxes, color=CRACKS)
            ax.set_axis_off()
            return
        values = scan.rms[chosen] * 100
        if len(scan.names) == 2:
            (x_name, y_name), (x, y) = scan.names, scan.axes
            low = max(np.nanmin(values), 1e-6)
            mesh = ax.pcolormesh(x, y, values.T, shading="nearest", cmap="viridis",
                                 norm=LogNorm(vmin=low, vmax=max(np.nanmax(values), low * 1.01)))
            self.colorbar = self.figure.colorbar(mesh, ax=ax, label="RMS distance (%)")
            best = fit.results[chosen].rms * 100
            if np.isfinite(best) and best > 0:              # levels must rise (an exact fit has RMS 0)
                ax.contour(x, y, values.T, levels=[best * c for c in CONTOURS], colors="white", linewidths=0.7)
            for i, result in enumerate(fit.results):
                if np.isfinite(result.k):
                    ax.plot(result.value(x_name), result.value(y_name), "o", color=curve_color(i),
                            markeredgecolor="white", markersize=7)
            ax.plot(slider[x_name], slider[y_name], "x", color="white", markersize=9, markeredgewidth=2.4)
            ax.plot(slider[x_name], slider[y_name], "x", color=SLIDER, markersize=8, markeredgewidth=1.2)
            self._axis(ax.set_xscale, ax.set_xlim, ax.set_xlabel, parameters[x_name], x)
            self._axis(ax.set_yscale, ax.set_ylim, ax.set_ylabel, parameters[y_name], y)
            ax.text(0.01, 0.01, f"map: {fit.results[chosen].curve.name}; lines at "
                    + " / ".join(f"{c:g}" for c in CONTOURS) + " × minimum",
                    transform=ax.transAxes, fontsize="x-small", color="white", va="bottom")
            return
        (name,), (x,) = scan.names, scan.axes
        for i, result in enumerate(fit.results):
            ax.plot(x, scan.rms[i] * 100, color=curve_color(i), linewidth=1.4)
            if np.isfinite(result.rms):
                ax.plot(result.value(name), result.rms * 100, "o", color=curve_color(i), markersize=6)
        ax.axvline(slider[name], color=SLIDER, linewidth=1.0)
        self._axis(ax.set_xscale, ax.set_xlim, ax.set_xlabel, parameters[name], x)
        ax.set_ylim(bottom=0)
        ax.set_ylabel("RMS distance (%)")

    @staticmethod
    def _axis(scale, limits, label, parameter, values) -> None:
        scale("log" if parameter.log else "linear")
        limits(values[0], values[-1])
        label(parameter.name + (" (log)" if parameter.log else ""))
