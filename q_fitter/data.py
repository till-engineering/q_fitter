"""Reads the input: the results of Pore_Detection (<ID>_results folders) and the crack reports of the
Fatigue_crack_labeler (<ID>_cracks.xlsx), matched by the ID.

Per image the pore parts of EVERY pore stress method are prepared once from labels.tif, the sample
frame (images.json) and the stress field – for the methods of pore_index exactly as Pore_Detection
does it (pores split pixel by pixel at the zone boundary):

    contribution of pore i = sum over its parts k of  w_k * W(σ_k)        (W: model.py)
        area      every pixel is a part:  w = 1,          σ = stress at the pixel
        centroid  pore part per zone:     w = part area,  σ = stress at the centroid of the part
        max       pore part per zone:     w = part area,  σ = highest stress in the part
        mean      the whole pore:         w = pore area,  σ = mean stress over its pixels
                  (only q_fitter, not in Pore_Detection; no split at the zone boundary)

The method is switched in the window ("run" = the pore_stress of the Pore_Detection run).

Positions: xi = x / length, zeta = z / thickness in the sample frame (zeta = 0 inner, 1 outer).
The cracks of the labeler (xi, zeta on the fracture surface) are drawn at the same xi, zeta on
every section of the ID; the Pareto of an ID is taken over the pores of all its sections.
"""

import glob
import math
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path, PureWindowsPath

import cv2
import numpy as np
import pandas as pd

from .config import RUN, resolve
from .files import is_empty, read_image, read_rows
from .model import weibull
from .stress import StressField, load_field

RESULTS_SUFFIX = "_results"
CRACKS_SUFFIX = "_cracks.xlsx"
CRACKS_SHEET = "Cracks"
ZONE_BOUNDARY = 0.5         # zeta of the boundary between inner and outer zone (as pore_index)
PORE_STRESS = ("centroid", "area", "max")      # the methods of pore_index (Pore_Detection)


@dataclass
class Crack:
    label: str              # C1, C2, … numbered over the ID
    image: str              # image of the labeler (fracture surface)
    xi: float
    zeta: float


@dataclass
class Image:
    """One section of an ID. note != "": no Pareto possible (reason shown instead)."""

    name: str
    note: str = ""
    warning: str = ""                       # usable, but something to check (e.g. other field in the run)
    info: str = ""                          # stress field, picture source
    run_method: str = ""                    # pore_stress of the Pore_Detection run
    pore_ids: np.ndarray = None             # (n,) pore numbers as in Pore_Detection
    pore_xi: np.ndarray = None              # (n,) xi of the pore centroid
    pore_zeta: np.ndarray = None            # (n,) zeta of the pore centroid (zone colour)
    pore_xy: np.ndarray = None              # (n, 2) centroid in picture px
    # method -> (part_pore, part_weight, part_sigma): (k,) index of the pore of every part, w, σ
    parts: dict = field(default_factory=dict)
    sample_area_px2: float = math.nan
    picture: np.ndarray = None              # straightened sample, RGB uint8, outer surface on top
    # picture px = scale * (frame px + margin): x to the right, z upwards
    scale: float = 1.0
    margin_px: float = 0.0
    length_px: float = 0.0
    thickness_px: float = 0.0

    @property
    def ok(self) -> bool:
        return not self.note

    def method(self, method: str = RUN) -> str:
        """The method actually used ("run" -> pore_stress of the run)."""
        return self.run_method if method == RUN else method

    def contributions(self, k: float, lam: float, method: str = RUN) -> np.ndarray:
        """A·W(σ) of every pore (px²) with the pore stress method (area, centroid, max, mean or run)."""
        part_pore, weight, sigma = self.parts[self.method(method)]
        return np.bincount(part_pore, weights=weight * weibull(sigma, k, lam), minlength=len(self.pore_ids))

    def to_picture(self, xi, zeta) -> tuple[np.ndarray, np.ndarray]:
        """(xi, zeta) -> picture px (x, y)."""
        x = self.scale * (np.asarray(xi) * self.length_px + self.margin_px)
        y = self.scale * (self.thickness_px + self.margin_px - np.asarray(zeta) * self.thickness_px)
        return x, y


@dataclass
class Sample:
    """One ID: its sections and the cracks of the labeler. An ID with cracks but without pore results
    has no sections; its cracks are still used in the fit (σ from the project stress field)."""

    id: str
    stress: StressField | None = None       # the stress field of the project (config.yaml input.stress_field)
    images: list[Image] = field(default_factory=list)
    cracks: list[Crack] = field(default_factory=list)
    crack_file: Path | None = None
    crack_note: str = ""                    # e.g. cracks without sample frame in the labeler
    pore_results: bool = True               # False: only a crack file (no <ID>_results in pores_dir)


def load_all(config: dict, report=print, pictures: bool = True) -> list[Sample]:
    """All IDs of input.pores_dir and all IDs with a crack file, sorted by ID. Every pore and every
    crack gets its σ from the ONE stress field of the project (input.stress_field). pictures=False:
    the sample pictures are not made (faster; for scripts without window)."""
    pores_dir = resolve(config["input"]["pores_dir"])
    if not pores_dir.is_dir():
        raise FileNotFoundError(f"config.yaml input.pores_dir: folder {pores_dir} does not exist")
    stress = load_field(resolve(config["input"]["stress_fields_dir"]), config["input"]["stress_field"])
    cracks = find_cracks(resolve(config["input"]["cracks_dir"]))
    pictures_dir = config["input"]["pictures_dir"]
    pictures_dir = resolve(pictures_dir) if not is_empty(pictures_dir) else None
    folders = sorted(p for p in pores_dir.iterdir() if p.is_dir() and p.name.endswith(RESULTS_SUFFIX))
    report(f"{len(folders)} IDs in {pores_dir}, crack files for {len(cracks)} IDs, stress field {stress.key}")

    def one(folder: Path) -> Sample:
        sample = load_sample(folder, stress, config["plot"], pictures, pictures_dir)
        if sample.id in cracks:
            sample.crack_file, sample.cracks, sample.crack_note = cracks[sample.id]
        report(f"  {sample.id}: {len(sample.images)} images, {len(sample.cracks)} cracks")
        for image in sample.images:
            if image.warning:
                report(f"    {image.name}: {image.warning}")
        return sample

    with ThreadPoolExecutor() as pool:
        samples = list(pool.map(one, folders))
    for orphan in sorted(set(cracks) - {s.id for s in samples}):
        path, own, note = cracks[orphan]
        samples.append(Sample(orphan, stress, cracks=own, crack_file=path, crack_note=note, pore_results=False))
        report(f"  {orphan}: no pore results, {len(own)} cracks (used in the fit)")
    return sorted(samples, key=lambda sample: sample.id)


def read_crack_table(path: Path) -> pd.DataFrame:
    """The crack rows of sheet Cracks: only rows with an image name and a crack number. Anything
    else on the sheet (empty rows, own calculations below the table) is ignored; xi / zeta as
    numbers (a text there counts as empty)."""
    table = pd.read_excel(path, sheet_name=CRACKS_SHEET)
    number = pd.to_numeric(table["crack_no"], errors="coerce")
    image = table["image"].astype(str).str.strip()
    table = table[number.notna() & table["image"].notna() & (image != "")].copy()
    for column in ("xi", "zeta"):
        table[column] = pd.to_numeric(table[column], errors="coerce")
    return table


def find_cracks(folder: Path) -> dict[str, tuple[Path, list[Crack], str]]:
    """ID -> (file, cracks, note) of every <ID>_cracks.xlsx below the folder (sheet Cracks)."""
    result = {}
    if not folder.is_dir():
        return result
    for path in sorted(folder.rglob("*" + CRACKS_SUFFIX)):
        if path.name.startswith("~$"):                  # lock file of an open Excel
            continue
        image_id = path.name[:-len(CRACKS_SUFFIX)]
        table = read_crack_table(path)
        placed = table.dropna(subset=["xi", "zeta"])
        cracks = [Crack(f"C{i + 1}", str(row.image), float(row.xi), float(row.zeta))
                  for i, row in enumerate(placed.itertuples())]
        missing = len(table) - len(placed)
        note = f"{missing} crack(s) without sample frame in the labeler (not shown)" if missing else ""
        result[image_id] = (path, cracks, note)
    return result


def load_sample(folder: Path, stress: StressField, plot: dict, pictures: bool = True,
                pictures_dir: Path | None = None) -> Sample:
    """pictures_dir (config.yaml input.pictures_dir): the originals are looked for in its folder <ID>
    first (see _picture_source)."""
    sample = Sample(folder.name[:-len(RESULTS_SUFFIX)], stress)
    own_pictures = pictures_dir / sample.id if pictures_dir is not None else None
    for row in read_rows(folder / "images.json"):
        try:
            sample.images.append(load_image(folder / row["image"], row, stress, plot, pictures, own_pictures))
        except Exception as error:                     # one bad image must not stop the program
            sample.images.append(Image(row["image"], note=f"cannot be read – {type(error).__name__}: {error}"))
    return sample


def load_image(folder: Path, row: dict, stress: StressField, plot: dict, pictures: bool = True,
               picture_dir: Path | None = None) -> Image:
    """One section; σ from the project field `stress`. If Pore_Detection used another field for it
    (images.json stress_field), the section is computed with the project field and warned about."""
    name = row["image"]
    frame = ("frame_length_px", "frame_thickness_px", "frame_angle_deg", "frame_origin_px")
    if is_empty(row.get("frame_length_px")):
        return Image(name, note="no sample frame found by Pore_Detection – no stress, no A·W(σ)")
    missing = [key for key in frame if is_empty(row.get(key))]
    if missing:
        return Image(name, note=f"sample frame incomplete in images.json ({', '.join(missing)} empty)")
    if is_empty(row.get("pore_stress")):
        return Image(name, note="pore_index was not run for this image (no pore stress method)")
    mode = row["pore_stress"]
    if mode not in PORE_STRESS:
        return Image(name, note=f"unknown pore_stress '{mode}'")
    run_field = row.get("stress_field")
    warning = ""
    if not is_empty(run_field) and str(run_field) != stress.key:
        warning = (f"Pore_Detection used stress field '{run_field}', computed here with the project field "
                   f"'{stress.key}' (config.yaml input.stress_field)")

    labels = read_image(folder / "labels.tif", cv2.IMREAD_UNCHANGED)
    flat = np.flatnonzero(labels)
    ids = labels.ravel()[flat]
    rows, cols = np.divmod(flat, labels.shape[1])
    length, thickness = float(row["frame_length_px"]), float(row["frame_thickness_px"])
    angle = math.radians(float(row["frame_angle_deg"]))
    (xy, xx), (zy, zx) = (-math.sin(angle), math.cos(angle)), (-math.cos(angle), -math.sin(angle))
    oy, ox = row["frame_origin_px"]
    dy, dx = rows - oy, cols - ox
    x, z = dx * xx + dy * xy, dx * zx + dy * zy
    xi, zeta = np.clip(x / length, 0, 1), np.clip(z / thickness, 0, 1)
    sigma = stress.evaluate(xi, zeta)

    pore_ids, index, count = np.unique(ids, return_inverse=True, return_counts=True)
    n = len(pore_ids)
    parts = _parts(index, n, xi, zeta, sigma, stress)

    margin = plot["picture_margin"] * max(length, thickness)
    scale = picture_scale(plot, max(length, thickness) + 2 * margin)
    image = Image(name, warning=warning, pore_ids=pore_ids, run_method=mode, parts=parts,
                  pore_xi=np.bincount(index, weights=xi, minlength=n) / count,
                  pore_zeta=np.bincount(index, weights=zeta, minlength=n) / count,
                  sample_area_px2=_number(row.get("sample_area_outer_px2")) + _number(row.get("sample_area_inner_px2")),
                  scale=scale, margin_px=margin, length_px=length, thickness_px=thickness)
    sx, sz = np.bincount(index, weights=x, minlength=n) / count, np.bincount(index, weights=z, minlength=n) / count
    image.pore_xy = np.column_stack([scale * (sx + margin), scale * (thickness + margin - sz)])

    image.info = f"field {stress.key} [{stress.unit}]"
    if pictures:
        original, source = _picture_source(folder, row, labels, picture_dir)
        image.picture = _straighten(original, scale, margin, length, thickness, (oy, ox), (xy, xx), (zy, zx))
        image.info += f"  ·  picture {source}"
    return image


def _parts(index, n, xi, zeta, sigma, stress) -> dict:
    """The parts (pore, w, σ) of every method; index = pore of every pixel, σ = stress at every pixel.
    area / centroid / max as pore_index of Pore_Detection (parts split at the zone boundary)."""
    part = 2 * index + (zeta >= ZONE_BOUNDARY)
    part_area = np.bincount(part, minlength=2 * n).astype(np.float64)
    used = part_area > 0
    zone_pore, zone_area = (np.arange(2 * n) // 2)[used], part_area[used]
    area = np.maximum(part_area, 1)
    centroid_sigma = stress.evaluate(np.bincount(part, weights=xi, minlength=2 * n) / area,
                                 np.bincount(part, weights=zeta, minlength=2 * n) / area)
    max_sigma = np.full(2 * n, -np.inf)                 # -inf: also right for negative stresses
    np.maximum.at(max_sigma, part, sigma)
    pore_area = np.bincount(index, minlength=n).astype(np.float64)
    return {
        "area": (index, np.ones(len(sigma)), sigma),
        "centroid": (zone_pore, zone_area, centroid_sigma[used]),
        "max": (zone_pore, zone_area, max_sigma[used]),
        "mean": (np.arange(n), pore_area, np.bincount(index, weights=sigma, minlength=n) / pore_area),
    }


def _picture_source(folder: Path, row: dict, labels: np.ndarray,
                    picture_dir: Path | None = None) -> tuple[np.ndarray, str]:
    """The original image: first in picture_dir (<input.pictures_dir>/<ID>, also its subfolders) by
    the file name of the path in images.json, then that path itself; else a picture made from the
    masks of the results."""
    paths = [str(row[key]) for key in ("draw_path", "path") if not is_empty(row.get(key))]
    path = _in_picture_dir(picture_dir, paths) if picture_dir is not None else None
    if path is not None:
        return _read_rgb(path), f"original ({path.parent})"
    for path in map(Path, paths):
        if path.is_file():
            return _read_rgb(path), "original"
    roi = folder / "roi_mask.tif"
    sample = read_image(roi, cv2.IMREAD_GRAYSCALE) > 0 if roi.is_file() else np.ones(labels.shape, bool)
    if sample.shape != labels.shape:                    # mask of another size: only the pores
        sample = np.ones(labels.shape, bool)
    gray = np.where(sample, 205, 250).astype(np.uint8)
    gray[labels > 0] = 30
    return np.dstack([gray] * 3), "from masks (original not found)"


def _number(value) -> float:
    """A number of images.json; empty: nan (e.g. a sample area: then Φ is nan, the fit is not affected)."""
    return math.nan if is_empty(value) else float(value)


def _in_picture_dir(picture_dir: Path, paths: list[str]) -> Path | None:
    """The image of images.json (file name of draw_path, then path) in picture_dir: directly in it,
    else in one of its subfolders; None if not there."""
    if not picture_dir.is_dir():
        return None
    names = list(dict.fromkeys(PureWindowsPath(p).name for p in paths))     # \ and / both separate
    for name in names:
        if (picture_dir / name).is_file():
            return picture_dir / name
    for name in names:
        found = sorted(f for f in picture_dir.rglob(glob.escape(name)) if f.is_file())
        if found:
            return found[0]
    return None


def _read_rgb(path: Path) -> np.ndarray:
    return cv2.cvtColor(read_image(path, cv2.IMREAD_COLOR), cv2.COLOR_BGR2RGB)


def picture_scale(plot: dict, edge_px: float) -> float:
    """Factor original px -> displayed px: plot.picture_scale, but the long edge (edge_px, with the
    margin) not below plot.picture_min_px (small pictures stay readable) and never enlarged."""
    factor = float(plot["picture_scale"])
    if not 0 < factor <= 1:
        raise ValueError(f"config.yaml plot.picture_scale: {factor} – allowed: 0 < factor <= 1")
    return min(1.0, max(factor, float(plot["picture_min_px"]) / edge_px))


def _straighten(original, scale, margin, length, thickness, origin, x_axis, z_axis) -> np.ndarray:
    """The sample straightened along its frame (as Pore_Detection's plots): outer surface on top."""
    width, height = round(scale * (length + 2 * margin)), round(scale * (thickness + 2 * margin))
    small = cv2.resize(original, None, fx=scale, fy=scale, interpolation=cv2.INTER_AREA) if scale < 1 else original
    (xy, xx), (zy, zx) = x_axis, z_axis
    oy, ox = origin
    shift_x = scale * (ox - margin * xx + (thickness + margin) * zx)
    shift_y = scale * (oy - margin * xy + (thickness + margin) * zy)
    matrix = np.array([[xx, -zx, shift_x], [xy, -zy, shift_y]], dtype=np.float64)
    return cv2.warpAffine(small, matrix, (width, height), flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP,
                          borderMode=cv2.BORDER_CONSTANT, borderValue=(255, 255, 255))

