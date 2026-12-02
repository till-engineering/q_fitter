"""A synthetic project in the file formats of Pore_Detection and the Fatigue_crack_labeler, for the
end-to-end test: no real pictures, only what the q fitter reads.

    <root>/input/stress_fields/bending.yaml, pulsating.yaml
    <root>/input/pores/<ID>_results/images.json + <image>/labels.tif (+ roi_mask.tif)
    <root>/input/cracks/<ID>_results/<ID>_cracks.xlsx (+ images.json, <image>/roi_mask.tif of the labeler)

Ground truth: the crack origins are drawn from the pore pixels (σ >= SIGMA_MIN) of the IDs with a
crack file, with probability ∝ W(σ) at TRUE_K, TRUE_LAMBDA – so the fit with pore stress 'area' must find
about these values (with weight none and cracks alike: the IDs are drawn from the same population).

Built-in special cases (each must be handled, not crash):
    S001   3 sections; one without sample frame (frame_length_px empty)
    S002   one section evaluated by Pore_Detection with another field (pulsating: warning)
    S003   one section without pore_index (pore_stress empty); crack file with a row without xi/zeta
           and a crack at the neutral axis (σ = 0: outside the range)
    S004   pores, but no crack file
    S005   crack file in the labeler format with images.json + roi_mask.tif (geometry check)
    S006   only a crack file (no pore results), the Excel with sheet Images (geometry, no outline)
"""

import json
from pathlib import Path

import cv2
import numpy as np
import pandas as pd

from q_fitter.model import weibull

TRUE_K, TRUE_LAMBDA = 8.0, 0.7
SIGMA_MIN = 0.5
LENGTH, THICKNESS, MARGIN = 600, 120, 10        # frame in px, margin of the picture around it
CRACKS_TOTAL = 600
FIELDS = {"bending": "abs(2*zeta - 1)", "pulsating": "zeta"}


def _write_tif(path: Path, array: np.ndarray) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    ok, data = cv2.imencode(".tif", array)
    assert ok
    path.write_bytes(data.tobytes())


def _write_table(path: Path, rows: list[dict]) -> None:
    """Column-wise JSON table as both programs write it."""
    columns = list(dict.fromkeys(key for row in rows for key in row))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({c: [row.get(c) for row in rows] for c in columns}), encoding="utf-8")


def _frame_row(image: str) -> dict:
    """Frame of angle 0: origin = bottom left corner of the frame (row, col)."""
    return {"image": image, "frame_length_px": float(LENGTH), "frame_thickness_px": float(THICKNESS),
            "frame_angle_deg": 0.0, "frame_origin_px": [float(MARGIN + THICKNESS), float(MARGIN)],
            "pixel_size_um": 2.0, "frame_wedge_deg": 0.0}


def _labels(rng: np.random.Generator, pores: int) -> np.ndarray:
    """Picture with `pores` round pores of radius 1..4 px inside the frame."""
    labels = np.zeros((THICKNESS + 2 * MARGIN, LENGTH + 2 * MARGIN), np.uint16)
    rows, cols = np.mgrid[0:labels.shape[0], 0:labels.shape[1]]
    for number in range(1, pores + 1):
        radius = rng.uniform(1, 4)
        r = rng.uniform(MARGIN + radius, MARGIN + THICKNESS - radius)
        c = rng.uniform(MARGIN + radius, MARGIN + LENGTH - radius)
        labels[((rows - r) ** 2 + (cols - c) ** 2 <= radius ** 2) & (labels == 0)] = number
    return labels


def _pixels(labels: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """xi, zeta of every pore pixel (as data.load_image computes them)."""
    rows, cols = np.nonzero(labels)
    xi = np.clip((cols - MARGIN) / LENGTH, 0, 1)
    zeta = np.clip((MARGIN + THICKNESS - rows) / THICKNESS, 0, 1)
    return xi, zeta


def make_project(root: Path, seed: int = 0) -> dict:
    """Writes the project below root; returns what was built (for the checks)."""
    rng = np.random.default_rng(seed)
    inp = root / "input"
    for key, formula in FIELDS.items():
        (inp / "stress_fields").mkdir(parents=True, exist_ok=True)
        (inp / "stress_fields" / f"{key}.yaml").write_text(
            f'name: {key}\nunit: "-"\nformula: "{formula}"\n', encoding="utf-8")

    sections = {"S001": 3, "S002": 2, "S003": 2, "S004": 2, "S005": 2}
    methods = ("area", "centroid", "max")
    pixels = {}                         # ID -> (xi, zeta) of the pore pixels of its usable sections
    for k, (sample, count) in enumerate(sections.items()):
        folder = inp / "pores" / f"{sample}_results"
        rows, xi_all, zeta_all = [], [], []
        for s in range(count):
            image = f"{sample}_synth_{s + 1:03d}"
            labels = _labels(rng, 150)
            _write_tif(folder / image / "labels.tif", labels)
            if s == 0:
                _write_tif(folder / image / "roi_mask.tif", np.full(labels.shape, 255, np.uint8))
            row = {**_frame_row(image), "sample_area_outer_px2": LENGTH * THICKNESS / 2,
                   "sample_area_inner_px2": LENGTH * THICKNESS / 2, "pore_stress": methods[(k + s) % 3],
                   "stress_field": "bending", "path": None}
            usable = True
            if sample == "S001" and s == 2:
                row.update(frame_length_px=None, frame_thickness_px=None, frame_note="no sample found")
                usable = False
            if sample == "S002" and s == 1:
                row["stress_field"] = "pulsating"
            if sample == "S003" and s == 1:
                row.update(pore_stress=None, stress_field=None)
                usable = False
            rows.append(row)
            if usable:
                xi, zeta = _pixels(labels)
                xi_all.append(xi)
                zeta_all.append(zeta)
        _write_table(folder / "images.json", rows)
        pixels[sample] = (np.concatenate(xi_all), np.concatenate(zeta_all))

    # crack origins: pore pixels of the IDs with a crack file, drawn ∝ W(σ) (σ of the project field)
    with_cracks = ["S001", "S002", "S003", "S005"]
    owner = np.concatenate([np.full(len(pixels[i][0]), n) for n, i in enumerate(with_cracks)])
    xi = np.concatenate([pixels[i][0] for i in with_cracks])
    zeta = np.concatenate([pixels[i][1] for i in with_cracks])
    sigma = np.abs(2 * zeta - 1)
    p = np.where(sigma >= SIGMA_MIN, weibull(sigma, TRUE_K, TRUE_LAMBDA), 0.0)
    drawn = rng.choice(len(p), CRACKS_TOTAL, p=p / p.sum())
    cracks = {i: [(float(xi[d]), float(zeta[d])) for d in drawn if owner[d] == n] for n, i in enumerate(with_cracks)}
    cracks["S003"] += [(0.5, 0.5), (np.nan, np.nan)]          # σ = 0 (outside), no position
    cracks["S006"] = [(0.3, 0.97), (0.6, 0.02), (0.8, 0.99)]   # ID without pore results

    for sample, own in cracks.items():
        folder = inp / "cracks" / f"{sample}_results"
        folder.mkdir(parents=True, exist_ok=True)
        table = pd.DataFrame([{"image": f"{sample}_fracture", "crack_no": n + 1, "xi": x, "zeta": z}
                              for n, (x, z) in enumerate(own)])
        with pd.ExcelWriter(folder / f"{sample}_cracks.xlsx", engine="openpyxl") as writer:
            table.to_excel(writer, sheet_name="Cracks", index=False)
            pd.DataFrame([{"image": f"{sample}_fracture", "frame_length_px": 610.0, "frame_thickness_px": 118.0,
                           "pixel_size_um": 2.0}]).to_excel(writer, sheet_name="Images", index=False)
        if sample == "S005":                                   # results folder of the labeler
            _write_table(folder / "images.json", [_frame_row(f"{sample}_fracture")])
            _write_tif(folder / f"{sample}_fracture" / "roi_mask.tif",
                       np.pad(np.full((THICKNESS, LENGTH), 255, np.uint8), MARGIN))
    used = sum(1 for own in cracks.values() for x, z in own
               if np.isfinite(x) and abs(2 * z - 1) >= SIGMA_MIN)
    return {"ids": sorted(set(sections) | set(cracks)), "cracks_in_range": used,
            "cracks_with_position": sum(1 for own in cracks.values() for x, _ in own if np.isfinite(x))}
