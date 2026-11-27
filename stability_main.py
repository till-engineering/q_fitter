"""Stability of the fitted q, without window: the samples are drawn again at random many times
(bootstrap, or exclude a random share and fit the rest; by ID, by section or both) and q is fitted to the measured curves for every
draw. Settings: stability.yaml (input, curves, g and q range: config.yaml). Maths: q_fitter/stability.py.
Start: .venv\\Scripts\\python stability_main.py
Writes <output_dir>/stability_<mode>_<unit>_<pore stress>.xlsx (sheets Summary, Runs, Settings) and .png.
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

from q_fitter.data import load_all, load_config, resolve  # noqa: E402
from q_fitter.plot import STYLE  # noqa: E402
from q_fitter.stability import load_settings, run  # noqa: E402


MIN_WIDTH, MAX_WIDTH = 5.0, 12.0    # inches of the plot
PLOT_MARGIN, WIDTH_PER_RUN = 2.0, 0.01


def plot(table: pd.DataFrame, summary: pd.DataFrame, used: dict, path) -> None:
    """Per curve: q of every draw over its rank (draws sorted by q; rank = column rank of the Excel,
    sheet Runs, sorted the same way), mean and median as thin lines. Compact: the width grows with
    the number of runs (WIDTH_PER_RUN), between MIN_WIDTH and MAX_WIDTH inches."""
    curves = list(summary["curve"])
    runs = int(used["runs"])
    width = min(MAX_WIDTH, max(MIN_WIDTH, PLOT_MARGIN + WIDTH_PER_RUN * runs))
    with matplotlib.rc_context(STYLE):
        figure, axes = plt.subplots(len(curves), 1, figsize=(width, 4.0 * len(curves)), squeeze=False,
                                    layout="constrained")
        for ax, (_, row) in zip(axes[:, 0], summary.iterrows()):
            own = table[table["curve"] == row["curve"]].dropna(subset=["q"])
            size = 18 if runs <= 100 else 8 if runs <= 500 else 3
            ax.scatter(own["rank"], own["q"], s=size, color="#1c7ed6", linewidths=0, label="q of the draw")
            mean, median = own["q"].mean(), own["q"].median()
            ax.axhline(mean, color="black", linewidth=0.6, label=f"mean {mean:.2f}")
            ax.axhline(median, color="#c2255c", linewidth=0.6, linestyle="--", label=f"median {median:.2f}")
            ax.set_title(f"{row['curve']}: all data q = {row['q_all_data']:.2f}, std {row['std']:.2f}",
                         loc="left", fontsize="medium")
            ax.set_xlabel("rank (draws sorted by q) = column 'rank' in the Excel")
            ax.set_xlim(0.5, runs + 0.5)
            ax.xaxis.set_major_locator(MaxNLocator(nbins=10, integer=True))
            ax.grid(axis="x", color="#dee2e6", linewidth=0.5)
            ax.set_ylabel("fitted q")
            ax.legend(fontsize="small", loc="upper left")
        kept = f", keep {used['keep_fraction']:g}" if used["mode"] == "exclude" else ""
        figure.suptitle(f"{used['mode']} by {used['unit']}{kept}, {runs} runs ({summary['different_draws'].iloc[0]} "
                        f"different)\n{used['ids']} IDs / {used['sections']} sections, target {used['target']}, "
                        f"pore stress {used['pore_stress']}, weight {used['weight']}", x=0.01, ha="left",
                        fontsize="medium")
        figure.savefig(path, dpi=150)
        plt.close(figure)


def main() -> int:
    config = load_config()
    settings = load_settings()
    samples = load_all(config, pictures=False)
    table, summary, fitter, used = run(samples, config, settings)

    folder = resolve(settings["output_dir"])
    folder.mkdir(parents=True, exist_ok=True)
    name = f"stability_{settings['mode']}_{settings['unit']}_{settings['pore_stress']}"
    try:
        with pd.ExcelWriter(folder / f"{name}.xlsx", engine="openpyxl") as writer:
            summary.to_excel(writer, sheet_name="Summary", index=False)
            table.to_excel(writer, sheet_name="Runs", index=False)
            pd.DataFrame(list(used.items()), columns=["setting", "value"]).to_excel(
                writer, sheet_name="Settings", index=False)
    except PermissionError:
        print(f"{folder / name}.xlsx is open in another program – close it and start again")
        return 1
    plot(table, summary, used, folder / f"{name}.png")

    print()
    print(f"{used['mode']} by {used['unit']}, {used['runs']} runs, seed {used['seed']}, "
          f"{used['ids']} IDs / {used['sections']} sections")
    with pd.option_context("display.width", 200, "display.max_columns", None, "display.precision", 3):
        print(summary.to_string(index=False))
    if summary["different_draws"].iloc[0] < used["runs"] / 2:
        print(f"note: only {summary['different_draws'].iloc[0]} different draws in {used['runs']} runs "
              f"(few units) – the spread says little")
    print(f"written: {folder / name}.xlsx, .png")
    return 0


if __name__ == "__main__":
    sys.exit(main())
