"""Stability of the fitted Weibull parameters k, λ, without window (maths: q_fitter/stability.py):

  runs        the data is drawn again at random many times (bootstrap, or exclude a random share;
              by ID, by section or both) and k, λ are fitted for every draw
  influence   every ID and the largest pores are left out one by one and k, λ fitted again: which ID,
              which pore determines the parameters most (Paretos)

Every fit is the fit of the window (Fitter.fit_selection). Settings: stability.yaml (input, target,
σ range and parameter ranges: config.yaml). Start: .venv\\Scripts\\python stability_main.py
Writes to <output_dir>/<name>.xlsx (sheets Summary, Runs, Influence IDs, Influence pores, Settings and the
compared distributions of the fit of all data: Curves, Cracks, Fit),
<name>.png (runs), <name>_influence_<curve>.png and <name>_distribution_model/cracks/both.png, name = stability_<mode>_<unit>_<pore stress>_weight-<weight>.
"""

import re
import sys

import numpy as np
import pandas as pd

from q_fitter.config import load_config, resolve
from q_fitter.data import load_all
from q_fitter.distplot import save_distributions
from q_fitter.fit import Fitter, write_tables
from q_fitter.stability import influence, load_settings, run
from q_fitter.stabilityplot import add_ranks, plot_influence, plot_runs


def main() -> int:
    config = load_config()
    settings = load_settings()
    if settings["seed"] is None:
        settings["seed"] = int(np.random.SeedSequence().entropy % 2**32)
    samples = load_all(config, pictures=False)
    fitter = Fitter(samples, config)
    method = settings["pore_stress"]
    names = [p.name for p in fitter.free]
    if not names:
        print("both parameters are fixed in config.yaml (weibull.k.fixed, weibull.lambda.fixed) – nothing to analyse")
        return 1
    full = fitter.fit(method)
    if not full.ok:
        print(f"no fit with all data: {full.note}")
        return 1

    runs = int(settings["runs"])
    table, summary, different = pd.DataFrame(), pd.DataFrame(), 0
    if runs:
        print(f"{runs} runs ({settings['mode']} by {settings['unit']}) ...")
        table, summary, different = run(fitter, settings)
        table = add_ranks(table, names)
    print("influence ...")
    ids, pores = influence(fitter, method, int(settings["influence"]["pores"]))

    pool = fitter.pool(method)
    used = {key: value for key, value in settings.items() if key != "influence"}
    used.update({"influence_pores": settings["influence"]["pores"], "influence_top": settings["influence"]["top"],
                 "target": fitter.target, "weight": fitter.weight, "sigma_min": fitter.sigma_min,
                 "sigma_top": fitter.sigma_top, "ids": len(pool.ids), "sections": len(pool.sections),
                 "different_draws": different})
    for parameter in fitter.parameters.values():
        used[f"{parameter.name}_range"] = f"{parameter.min:g} .. {parameter.max:g}" + (" (log)" if parameter.log else "")
        used[f"{parameter.name}_fixed"] = parameter.fixed

    folder = resolve(settings["output_dir"])
    folder.mkdir(parents=True, exist_ok=True)
    name = f"stability_{settings['mode']}_{settings['unit']}_{method}_weight-{fitter.weight}"
    try:
        with pd.ExcelWriter(folder / f"{name}.xlsx", engine="openpyxl") as writer:
            summary.to_excel(writer, sheet_name="Summary", index=False)
            table.to_excel(writer, sheet_name="Runs", index=False)
            ids.to_excel(writer, sheet_name="Influence IDs", index=False)
            pores.to_excel(writer, sheet_name="Influence pores", index=False)
            pd.DataFrame(list(used.items()), columns=["setting", "value"]).to_excel(
                writer, sheet_name="Settings", index=False)
            write_tables(None, fitter.tables(full), writer)     # the compared distributions of all data
    except PermissionError:
        print(f"{folder / name}.xlsx is open in another program – close it and start again")
        return 1

    head = (f"{len(pool.ids)} IDs / {len(pool.sections)} sections, target {fitter.target}, weight {fitter.weight}, "
            f"pore stress {method}, σ {fitter.sigma_min:g} .. {fitter.sigma_top:.3g}")
    if runs:
        kept = f", keep {settings['keep_fraction']:g}" if settings["mode"] == "exclude" else ""
        plot_runs(table, summary, names, f"{settings['mode']} by {settings['unit']}{kept}, {runs} runs "
                  f"({different} different)\n{head}", folder / f"{name}.png",
                  tuple(p.name for p in fitter.free if p.log))
    for result in full.results:
        values = {p: result.value(p) for p in names}
        safe = re.sub(r"[^\w.-]+", "_", result.curve.name).strip("_")
        plot_influence(ids, pores, result.curve.name, names, values, int(settings["influence"]["top"]),
                       f"influence on the fit of {result.curve.name}: "
                       + ", ".join(f"{p} = {v:.3g}" for p, v in values.items()) + f"\n{head}",
                       folder / f"{name}_influence_{safe}.png")

    save_distributions(fitter, full, int(config["fit"]["bins"]),
                       lambda kind: folder / f"{name}_distribution_{kind}.png", 150)

    print()
    for result in full.results:
        print(f"{result.curve.name}: k = {result.k:.4g}, λ = {result.lam:.4g}, RMS {100 * result.rms:.2f} %"
              + (f"  (at the edge of the range: {', '.join(result.at_limit)})" if result.at_limit else "")
              + (f"  (not determined by the data: {', '.join(result.undetermined)})" if result.undetermined else ""))
    if runs:
        with pd.option_context("display.width", 200, "display.max_columns", None, "display.precision", 3):
            print(summary.to_string(index=False))
        if different < runs / 2:
            print(f"note: only {different} different draws in {runs} runs (few units) – the spread says little")
    print(f"written to {folder}: {name}.xlsx, .png, _influence_*.png, _distribution_*.png")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, FileNotFoundError) as error:    # a setting or an input file: the message is enough
        print(f"error: {error}")
        sys.exit(1)
