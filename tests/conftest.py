"""Synthetic data in memory for the tests (nothing is read from input/): IDs with sections whose pore
parts and cracks are made up, and the settings the code needs."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from q_fitter.config import Parameter  # noqa: E402
from q_fitter.data import Crack, Image, Sample  # noqa: E402
from q_fitter.stress import StressField  # noqa: E402

BENDING = StressField("bending", "Bending (relative)", "-", formula="abs(2*zeta - 1)")


def make_image(name: str, rng: np.random.Generator, pores: int, field: StressField = BENDING) -> Image:
    """A section with `pores` pores of 1..40 pixels; per pixel a zeta near the pore centre. The parts
    of 'area' (every pixel) and 'mean' (whole pore) are made like data._parts does."""
    zeta_centre = rng.uniform(0, 1, pores)
    xi_centre = rng.uniform(0, 1, pores)
    size = rng.integers(1, 40, pores)
    index = np.repeat(np.arange(pores), size)
    zeta = np.clip(zeta_centre[index] + rng.normal(0, 0.004, len(index)), 0, 1)
    xi = np.clip(xi_centre[index] + rng.normal(0, 0.004, len(index)), 0, 1)
    sigma = field.evaluate(xi, zeta)
    area = np.bincount(index, minlength=pores).astype(float)
    parts = {"area": (index, np.ones(len(index)), sigma),
             "mean": (np.arange(pores), area, np.bincount(index, weights=sigma, minlength=pores) / area)}
    return Image(name, run_method="area", pore_ids=np.arange(1, pores + 1), parts=parts,
                 pore_xi=xi_centre, pore_zeta=zeta_centre, sample_area_px2=1e6)


def make_samples(seed: int = 3, ids: int = 5, sections: int = 2, pores: int = 300, cracks: int = 6) -> list[Sample]:
    rng = np.random.default_rng(seed)
    samples = []
    for i in range(ids):
        sample = Sample(f"S{i + 1:03d}", BENDING)
        sample.images = [make_image(f"S{i + 1:03d}_img{k}", rng, pores) for k in range(sections)]
        sample.cracks = [Crack(f"C{c + 1}", "fracture", float(rng.uniform(0, 1)), float(rng.choice([0.03, 0.97])
                         + rng.normal(0, 0.05))) for c in range(cracks)]
        samples.append(sample)
    return samples


def make_config(target: str = "cracks", k_fixed=None, lam_fixed=None, curves=None, weight: str = "none") -> dict:
    return {
        "fit": {"target": target, "weight": weight, "sigma_min": 0.5, "sigma_max": 1.0, "points": 101,
                "scan": 25, "bins": 10, "curves": curves or []},
        "parameters": {"k": Parameter("k", 0.5, 60.0, False, 10.0, k_fixed),
                       "lambda": Parameter("lambda", 0.05, 20.0, True, 1.0, lam_fixed)},
    }


@pytest.fixture(scope="session")
def samples() -> list[Sample]:
    return make_samples()
