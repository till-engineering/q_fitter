"""config.yaml: reading, checking, and the allowed values of the settings.

Everything is checked once when the file is read, so a wrong setting stops the start with a clear
message instead of failing later in a code path that happens to use it.
"""

import math
from dataclasses import dataclass
from pathlib import Path

import yaml

PROJECT_DIR = Path(__file__).resolve().parent.parent
CONFIG = PROJECT_DIR / "config.yaml"

RUN = "run"                                     # pore stress of the Pore_Detection run (images.json)
METHODS = ("area", "centroid", "max", "mean")   # pore stress methods of q_fitter (data.py)
TARGETS = ("formula", "cracks")                 # what the parameters are fitted to (fit.py)
FORMULA, CRACKS = TARGETS
WEIGHTS = ("none", "cracks")                    # how the IDs count in the model curve (pool.py)
PARAMETERS = ("k", "lambda")                    # the parameters of W(σ): shape k, scale λ (model.py)


@dataclass(frozen=True)
class Parameter:
    """One parameter of W(σ): its range (slider and fit), start value, scale and whether it is fixed.

    The fit works in 'units': the value itself, or log10 of it for a logarithmic parameter, so that
    a scan and a refinement are evenly spaced on the scale the parameter is shown on."""

    name: str
    min: float
    max: float
    log: bool
    start: float
    fixed: float | None             # None: fitted; a number: held at this value in every fit

    @property
    def free(self) -> bool:
        return self.fixed is None

    def to_unit(self, value):
        return math.log10(value) if self.log else value

    def from_unit(self, unit):
        return 10.0 ** unit if self.log else unit


def resolve(path) -> Path:
    path = Path(path)
    return path if path.is_absolute() else PROJECT_DIR / path


REQUIRED = (                                    # keys read by the code (a missing one: clear message)
    "input.pores_dir", "input.cracks_dir", "input.stress_fields_dir", "input.stress_field", "input.pictures_dir",
    "stress.pore_stress",
    *(f"weibull.{p}.{key}" for p in PARAMETERS for key in ("min", "max", "log", "start", "fixed")),
    "weibull.slider_steps",
    "fit.target", "fit.weight", "fit.sigma_min", "fit.sigma_max", "fit.points", "fit.scan", "fit.panel_height_px",
    "fit.bins",
    "plot.top", "plot.numbered", "plot.red_top", "plot.picture_labels", "plot.pareto_min_px",
    "plot.pareto_min_share", "plot.max_height_ratio", "plot.min_height_px", "plot.picture_scale",
    "plot.picture_min_px", "plot.picture_margin", "plot.font_size", "plot.pi_factor",
    "output.plots_dir", "output.dpi",
    "geometry.tolerance_percent", "geometry.wedge_max_deg", "geometry.output_dir", "geometry.plot_height_px",
)


def require(settings: dict, keys, file: str) -> None:
    """Every key (a.b.c) is in settings, else ValueError naming the missing ones."""
    missing = []
    for key in keys:
        level = settings
        for part in key.split("."):
            if not isinstance(level, dict) or part not in level:
                missing.append(key)
                break
            level = level[part]
    if missing:
        raise ValueError(f"{file}: missing setting(s) {', '.join(missing)} – compare with the file in the "
                         f"repository (README.md)")


def load_config() -> dict:
    with open(CONFIG, encoding="utf-8") as file:
        config = yaml.safe_load(file) or {}
    require(config, REQUIRED, "config.yaml")
    _allowed(config["stress"]["pore_stress"], (RUN, *METHODS), "stress.pore_stress")
    if not str(config["input"].get("stress_field") or "").strip():
        raise ValueError("config.yaml input.stress_field: the stress field of the project is needed "
                         "(file name in input.stress_fields_dir without .yaml)")
    pictures_dir = config["input"]["pictures_dir"]
    if pictures_dir is not None and str(pictures_dir).strip() and not resolve(pictures_dir).is_dir():
        raise ValueError(f"config.yaml input.pictures_dir: folder {resolve(pictures_dir)} does not exist "
                         f"(null = the paths in images.json)")
    fit = config["fit"]
    _allowed(fit["target"], TARGETS, "fit.target")
    _allowed(fit["weight"], WEIGHTS, "fit.weight")
    if not 0 < float(fit["sigma_min"]) < float(fit["sigma_max"]):
        raise ValueError("config.yaml fit: 0 < sigma_min < sigma_max needed")
    if int(fit["points"]) < 3 or int(fit["scan"]) < 3:
        raise ValueError("config.yaml fit: points and scan at least 3")
    if int(fit["bins"]) < 1:
        raise ValueError("config.yaml fit: bins at least 1")
    config["parameters"] = load_parameters(config["weibull"])
    if int(config["weibull"]["slider_steps"]) < 10:
        raise ValueError("config.yaml weibull.slider_steps: at least 10")
    return config


def load_parameters(weibull: dict) -> dict[str, Parameter]:
    """weibull.k, weibull.lambda of config.yaml -> Parameter (checked: 0 < min < max, start and fixed inside)."""
    parameters = {}
    for name in PARAMETERS:
        entry = weibull[name]
        low, high = float(entry["min"]), float(entry["max"])
        start, fixed = float(entry["start"]), entry.get("fixed")
        where = f"config.yaml weibull.{name}"
        if not 0 < low < high:
            raise ValueError(f"{where}: 0 < min < max needed (W(σ) needs k > 0 and λ > 0)")
        if not low <= start <= high:
            raise ValueError(f"{where}.start = {start:g} outside [{low:g}, {high:g}]")
        if fixed is not None:
            fixed = float(fixed)
            if not low <= fixed <= high:
                raise ValueError(f"{where}.fixed = {fixed:g} outside [{low:g}, {high:g}]")
        parameters[name] = Parameter(name, low, high, bool(entry["log"]), start, fixed)
    return parameters


def _allowed(value, allowed, key: str) -> None:
    if value not in allowed:
        raise ValueError(f"config.yaml {key}: '{value}' – allowed: {', '.join(allowed)}")
