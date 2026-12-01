r"""Check of the input data: the pore parts of q_fitter (σ per part, data.py) against Pore_Detection.
Pore_Detection writes A·g^q of every pore for the q of its run (weighted_area_q…_px2 in pores.json);
the same sum Σ w σ^q over the parts of q_fitter must give the same numbers. This checks the stresses
and areas of the parts – the Weibull model is computed from exactly these parts.

    .venv\Scripts\python test_data\check_contributions.py
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from q_fitter.config import load_config, resolve  # noqa: E402
from q_fitter.data import load_all  # noqa: E402

config = load_config()
worst = 0.0
for sample in load_all(config, report=lambda text: None, pictures=False):
    for image in sample.images:
        if not image.ok:
            print(f"{image.name}: skipped – {image.note}")
            continue
        folder = resolve(config["input"]["pores_dir"]) / f"{sample.id}_results" / image.name
        pores = json.loads((folder / "pores.json").read_text(encoding="utf-8"))
        assert list(pores["pore_id"]) == list(image.pore_ids), "pore ids differ"
        part_pore, weight, sigma = image.parts[image.run_method]
        for column in [c for c in pores if c.startswith("weighted_area_q")]:
            q = float(column[len("weighted_area_q"):-len("_px2")].replace("_", "."))
            ours = np.bincount(part_pore, weights=weight * sigma ** q, minlength=len(image.pore_ids))
            expected = np.array(pores[column], dtype=float)
            error = np.max(np.abs(ours - expected) / np.maximum(np.abs(expected), 1e-12))
            worst = max(worst, error)
        print(f"{image.name}: {len(image.pore_ids)} pores ok")
print(f"largest relative difference: {worst:.2e}")
