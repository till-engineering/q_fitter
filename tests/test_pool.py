"""The binned model of pool.py against the plain sum over every part, the selections and the
weighting of the IDs."""

import numpy as np
import pytest

from q_fitter.data import Crack, Sample
from q_fitter.model import weibull
from q_fitter.pool import Pool, crack_stresses

from .conftest import BENDING, make_samples

GRID = np.linspace(0.5, 1.0, 101)


def parts_of(samples, method, skip=None):
    """(w, σ) of every part in the range per ID; skip(image name, pore) -> True leaves a part out."""
    per_id = []
    for sample in samples:
        weight, sigma = [np.empty(0)], [np.empty(0)]
        for image in sample.images:
            pore, w, s = image.parts[image.method(method)]
            keep = (s >= GRID[0]) & (s <= GRID[-1])
            if skip is not None:
                keep &= ~np.array([skip(image.name, p) for p in pore], dtype=bool)
            weight.append(w[keep])
            sigma.append(s[keep])
        per_id.append((np.concatenate(weight), np.concatenate(sigma)))
    return per_id


def exact_curve(weight, sigma, k, lam):
    values = weight * weibull(sigma, k, lam)
    return np.array([values[sigma <= g].sum() for g in GRID]) / values.sum()


def exact_model(samples, method, k, lam, skip=None):
    """F pooled over all parts, without bins."""
    per_id = parts_of(samples, method, skip)
    return exact_curve(np.concatenate([w for w, _ in per_id]), np.concatenate([s for _, s in per_id]), k, lam)


def model(pool, selection, k, lam, weighting="none"):
    return pool.curves(pool.prepare(selection, weighting), k, lam)[0]


@pytest.mark.parametrize("method", ["area", "mean"])
@pytest.mark.parametrize("k, lam", [(1, 10), (10, 1), (40, 0.6), (60, 0.05), (5, 20)])
def test_binned_equals_exact(samples, method, k, lam):
    pool = Pool(samples, method, GRID)
    assert np.max(np.abs(model(pool, pool.everything(), k, lam) - exact_model(samples, method, k, lam))) < 1e-6


def test_without_id(samples):
    pool = Pool(samples, "area", GRID)
    selection = pool.without_id(2)
    expected = exact_model(samples[:2] + samples[3:], "area", 12, 0.8)
    assert np.max(np.abs(model(pool, selection, 12, 0.8) - expected)) < 1e-6
    assert selection.cracks[2] == 0 and selection.cracks.sum() == len(samples) - 1


def test_without_pore(samples):
    pool = Pool(samples, "area", GRID)
    section, pore, _ = pool.pore_contributions(12, 0.8, "none")[0]
    image = pool.sections[section].image
    left_out = model(pool, pool.without_pore(section, pore), 12, 0.8)
    expected = exact_model(samples, "area", 12, 0.8, skip=lambda name, p: name == image.name and p == pore)
    assert np.max(np.abs(left_out - expected)) < 1e-6
    assert np.max(np.abs(left_out - model(pool, pool.everything(), 12, 0.8))) > 1e-6


def test_pore_shares(samples):
    pool = Pool(samples, "mean", GRID)
    ranked = pool.pore_contributions(10, 1.0, "none")
    section, pore, share = ranked[0]
    image = pool.sections[section].image
    assert share > 0 and image.contributions(10, 1.0, "mean")[pore] > 0
    assert sum(s for *_, s in ranked) == pytest.approx(1.0)
    assert all(a[2] >= b[2] for a, b in zip(ranked, ranked[1:]))
    assert sum(s for *_, s in pool.pore_contributions(10, 1.0, "cracks")) == pytest.approx(1.0)


def test_target_counts_cracks(samples):
    pool = Pool(samples, "area", GRID)
    everything = pool.target(pool.everything())
    sigma = np.concatenate([crack_stresses(s, GRID[0], GRID[-1]) for s in samples])
    assert np.allclose(everything.values, [np.mean(sigma <= g) for g in GRID])
    selection = pool.everything()
    selection.cracks[0] = 2
    doubled = pool.target(selection)
    first = crack_stresses(samples[0], GRID[0], GRID[-1])
    both = np.concatenate([sigma, first])
    assert np.allclose(doubled.values, [np.mean(both <= g) for g in GRID])


# ------------------------------------------------------------------ weight: cracks

def test_weight_by_cracks_is_mean_of_id_curves(samples):
    """F = Σ k_ID F_ID / Σ k_ID, every ID curve normalized by itself."""
    pool = Pool(samples, "area", GRID)
    k = np.array([len(crack_stresses(s, GRID[0], GRID[-1])) for s in samples], dtype=float)
    curves = [exact_curve(w, s, 12, 0.8) for w, s in parts_of(samples, "area")]
    expected = np.tensordot(k / k.sum(), np.array(curves), axes=1)
    assert np.max(np.abs(model(pool, pool.everything(), 12, 0.8, "cracks") - expected)) < 1e-6


def test_weight_by_cracks_ignores_section_count():
    """An ID counted with two identical sections gives the same curve as with one."""
    samples = make_samples(seed=11, ids=3, sections=1)
    doubled = make_samples(seed=11, ids=3, sections=1)
    doubled[0].images = doubled[0].images * 2
    a = Pool(samples, "area", GRID)
    b = Pool(doubled, "area", GRID)
    assert np.allclose(model(a, a.everything(), 12, 0.8, "cracks"), model(b, b.everything(), 12, 0.8, "cracks"))
    assert not np.allclose(model(a, a.everything(), 12, 0.8, "none"), model(b, b.everything(), 12, 0.8, "none"))


def test_weight_by_cracks_ids_without_cracks_or_pores():
    samples = make_samples(seed=4, ids=3)
    samples[1].cracks = []                                   # pores, no cracks: does not count
    only_cracks = Sample("S999", BENDING, pore_results=False, cracks=[Crack("C1", "f", 0.5, 0.99)] * 3)
    pool = Pool(samples + [only_cracks], "area", GRID)
    k = np.array([len(crack_stresses(s, GRID[0], GRID[-1])) for s in samples + [only_cracks]], dtype=float)
    per_id = parts_of(samples, "area")
    pooled = exact_curve(np.concatenate([w for w, _ in per_id]), np.concatenate([s for _, s in per_id]), 12, 0.8)
    own = [exact_curve(w, s, 12, 0.8) for w, s in per_id]
    expected = (k[0] * own[0] + k[2] * own[2] + k[3] * pooled) / (k[0] + k[2] + k[3])
    assert k[1] == 0 and k[3] == 3
    assert np.max(np.abs(model(pool, pool.everything(), 12, 0.8, "cracks") - expected)) < 1e-6


def test_weight_by_cracks_follows_draws(samples):
    """An ID drawn twice counts twice in model and target."""
    pool = Pool(samples, "area", GRID)
    selection = pool.everything()
    selection.cracks[0] = 2
    selection.sections[pool.section_id == 0] = 2
    k = np.array([len(c) for c in pool.cracks], dtype=float)
    k[0] *= 2
    curves = [exact_curve(w, s, 12, 0.8) for w, s in parts_of(samples, "area")]
    expected = np.tensordot(k / k.sum(), np.array(curves), axes=1)
    assert np.max(np.abs(model(pool, selection, 12, 0.8, "cracks") - expected)) < 1e-6
