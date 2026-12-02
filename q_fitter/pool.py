"""The data of the fit for one pore stress method (FIT.md): all pore parts with σ in [sigma_min,
sigma_top] of all sections, and the crack stresses of every ID. Fit, stability analysis and influence
analysis all compute the model from here, through the same two functions (prepare, curves), with a
Selection saying which data is in.

The model curve for (k, λ) is a weighted mean of normalized pore curves ("rows"):

    F(s) = Σ_r a_r F_r(s) / Σ_r a_r,     F_r(s) = Σ_{k in r, σ_k <= s} w_k W(σ_k) / Σ_{k in r} w_k W(σ_k)

    fit.weight = none     one row: all pores of all sections pooled, a = 1
    fit.weight = cracks   one row per ID (its sections pooled), a = number of its cracks in
                          [sigma_min, sigma_top]: the cracks of an ID come from ITS pores, so its pore
                          curve counts as often as it has cracks. An ID with cracks but no pores in the
                          range (e.g. no pore results) gets the pooled curve of all pores instead; IDs
                          without cracks do not count (their pores only in that pooled curve).

Speed: the parts (with 'area' every pore pixel) are summed once into fine bins: SUB_BINS bins per
interval of the comparison grid, aligned with it, so a part is counted at exactly the same grid
points as without bins. Per row and bin Σ w and Σ w σ are kept; W is taken at the weighted mean σ.
The error of that (W curved within a bin of width (sigma_top - sigma_min) / 3200) is below 1e-5 of a
contribution for k up to 100 – far below anything visible – and a fit then costs the same for a
million parts as for a thousand. Only the occupied (row, bin) pairs are evaluated.
"""

from dataclasses import dataclass

import numpy as np

from .config import WEIGHTS
from .curves import Curve, crack_curve
from .data import Image, Sample
from .model import log_weibull

SUB_BINS = 32               # bins per interval of the comparison grid
CHUNK = 256                 # parameter points per model evaluation (memory: CHUNK x occupied bins)
NONE, BY_CRACKS = WEIGHTS


def crack_stresses(sample: Sample, sigma_min: float, sigma_top: float) -> np.ndarray:
    """σ at every crack origin of the ID (stress field of the project), only the cracks in
    [sigma_min, sigma_top]; also for an ID without pore results."""
    if sample.stress is None or not sample.cracks:
        return np.empty(0)
    sigma = np.atleast_1d(sample.stress.evaluate([c.xi for c in sample.cracks], [c.zeta for c in sample.cracks]))
    sigma = np.asarray(sigma, dtype=np.float64)
    return sigma[(sigma >= sigma_min) & (sigma <= sigma_top)]


@dataclass
class Section:
    id_index: int               # index into Pool.ids
    image: Image


@dataclass
class _PoreParts:
    """The parts of one section in the range, sorted by pore (for leaving out one pore)."""
    pore: np.ndarray            # index of the pore in its image
    bin: np.ndarray
    weight: np.ndarray
    sigma: np.ndarray


@dataclass
class Selection:
    """Which data is in: how often every section counts (0 = left out, 2 = drawn twice), how often the
    cracks of every ID count, and optionally one pore left out (section index, pore index)."""
    sections: np.ndarray
    cracks: np.ndarray
    left_out_pore: tuple[int, int] | None = None


@dataclass
class Prepared:
    """Selected data ready for model curves: the occupied (row, bin) pairs sorted by (row, grid
    point), and the weight a_r of every row (normalized to Σ = 1)."""
    weight: np.ndarray          # Σ w of every pair
    sigma: np.ndarray           # weighted mean σ of every pair
    starts: np.ndarray          # first pair of every (row, grid point) key
    keys: np.ndarray            # row * grid points + grid index of every key
    row_starts: np.ndarray      # first pair of every row
    row_sizes: np.ndarray       # pairs of every row (every row has at least one)
    row_weight: np.ndarray      # a_r / Σ a
    id_weight: np.ndarray       # per ID: the a_r / Σ a of its own row (0: not a row of its own)
    pooled_weight: float        # a / Σ a of the pooled row (none: 1; cracks: IDs without pores)
    id_totals: np.ndarray       # per ID: Σ w of its parts (0: no pores in the range)


class Pool:
    def __init__(self, samples: list[Sample], method: str, grid: np.ndarray):
        self.method, self.grid = method, grid
        self.sigma_min, self.sigma_top = float(grid[0]), float(grid[-1])
        self.n_bins = (len(grid) - 1) * SUB_BINS + 1
        self.grid_of_bin = np.ceil(np.arange(self.n_bins) / SUB_BINS).astype(int)    # first grid point counting a bin

        self.ids: list[str] = []
        self.cracks: list[np.ndarray] = []                         # σ of the cracks of every ID
        self.sections: list[Section] = []
        self._parts: list[_PoreParts] = []
        weights, moments = [], []
        for sample in samples:
            images = [image for image in sample.images if image.ok]
            if not images and not sample.cracks:
                continue                        # neither pores nor cracks: nothing to fit
            self.ids.append(sample.id)
            self.cracks.append(crack_stresses(sample, self.sigma_min, self.sigma_top))
            for image in images:
                pore, weight, sigma = image.parts[image.method(method)]
                keep = (sigma >= self.sigma_min) & (sigma <= self.sigma_top) & (weight > 0)
                pore, weight, sigma = pore[keep], weight[keep].astype(np.float64), sigma[keep].astype(np.float64)
                bins = self._bin_of(sigma)
                weights.append(np.bincount(bins, weights=weight, minlength=self.n_bins))
                moments.append(np.bincount(bins, weights=weight * sigma, minlength=self.n_bins))
                order = np.argsort(pore, kind="stable")
                self._parts.append(_PoreParts(pore[order], bins[order], weight[order], sigma[order]))
                self.sections.append(Section(len(self.ids) - 1, image))
        self.weight = np.array(weights).reshape(len(self.sections), self.n_bins)
        self.moment = np.array(moments).reshape(len(self.sections), self.n_bins)
        self.section_id = np.array([s.id_index for s in self.sections], dtype=int)
        self.crack_counts = np.array([len(c) for c in self.cracks], dtype=np.float64)
        self._everything: dict[str, Prepared | None] = {}

    def _bin_of(self, sigma: np.ndarray) -> np.ndarray:
        """Bin of every σ: bin 0 = sigma_min, bin b covers (σ_{b-1}, σ_b]; grid point j = bin j·SUB_BINS,
        so a part is in the cumulated sum of grid point j exactly when σ <= grid[j]."""
        position = (sigma - self.sigma_min) / (self.sigma_top - self.sigma_min) * (self.n_bins - 1)
        return np.clip(np.ceil(position - 1e-9), 0, self.n_bins - 1).astype(int)

    # ---------------------------------------------------------------- selections

    def everything(self) -> Selection:
        return Selection(np.ones(len(self.sections)), np.ones(len(self.ids)))

    def without_id(self, index: int) -> Selection:
        selection = self.everything()
        selection.sections[self.section_id == index] = 0
        selection.cracks[index] = 0
        return selection

    def without_pore(self, section: int, pore: int) -> Selection:
        selection = self.everything()
        selection.left_out_pore = (section, pore)
        return selection

    def has_pores(self) -> bool:
        return bool(self.weight.sum() > 0)

    # ---------------------------------------------------------------- model

    def _per_id(self, selection: Selection) -> tuple[np.ndarray, np.ndarray]:
        """(Σ w, Σ w σ) per ID and bin of the selected data: (ids, bins) each."""
        weight = np.zeros((len(self.ids), self.n_bins))
        moment = np.zeros((len(self.ids), self.n_bins))
        np.add.at(weight, self.section_id, selection.sections[:, None] * self.weight)
        np.add.at(moment, self.section_id, selection.sections[:, None] * self.moment)
        if selection.left_out_pore is not None:
            section, pore = selection.left_out_pore
            parts = self._parts[section]
            lo, hi = np.searchsorted(parts.pore, [pore, pore + 1])
            row, copies = self.section_id[section], selection.sections[section]
            np.subtract.at(weight[row], parts.bin[lo:hi], copies * parts.weight[lo:hi])
            np.subtract.at(moment[row], parts.bin[lo:hi], copies * parts.weight[lo:hi] * parts.sigma[lo:hi])
            weight[row] = np.where(weight[row] > 1e-9 * max(weight[row].max(initial=0), 1), weight[row], 0.0)
        return weight, moment

    def prepare(self, selection: Selection, weighting: str) -> Prepared | None:
        """The selected data as rows for curves() (module docstring); None: no pores in the range."""
        everything = selection.left_out_pore is None and np.all(selection.sections == 1) \
            and np.all(selection.cracks == 1)
        if everything and weighting in self._everything:
            return self._everything[weighting]
        weight, moment = self._per_id(selection)
        totals = weight.sum(axis=1)
        prepared = None
        if totals.sum() > 0:
            pooled = (weight.sum(axis=0), moment.sum(axis=0))
            if weighting == NONE:
                rows, row_a, id_a, pooled_a = [pooled], np.array([1.0]), np.zeros(len(self.ids)), 1.0
            else:
                cracks = selection.cracks * self.crack_counts
                has = totals > 0
                own = [i for i in range(len(self.ids)) if has[i] and cracks[i] > 0]
                borrowed = float(cracks[~has].sum())             # cracks of IDs without pores in the range
                total = cracks[has].sum() + borrowed
                if total <= 0:                                    # no cracks at all: pooled
                    rows, row_a, id_a, pooled_a = [pooled], np.array([1.0]), np.zeros(len(self.ids)), 1.0
                else:
                    rows = [(weight[i], moment[i]) for i in own]
                    row_a = [cracks[i] / total for i in own]
                    id_a = np.zeros(len(self.ids))
                    id_a[own] = row_a
                    pooled_a = borrowed / total
                    if borrowed > 0:
                        rows.append(pooled)
                        row_a.append(pooled_a)
                    row_a = np.array(row_a)
            prepared = self._pairs(rows, row_a, id_a, pooled_a, totals)
        if everything:
            self._everything[weighting] = prepared
        return prepared

    def _pairs(self, rows, row_a, id_a, pooled_a, totals) -> Prepared:
        points = len(self.grid)
        row_index, bins, weights, moments = [], [], [], []
        for r, (weight, moment) in enumerate(rows):
            occupied = np.flatnonzero(weight > 0)
            row_index.append(np.full(len(occupied), r))
            bins.append(occupied)
            weights.append(weight[occupied])
            moments.append(moment[occupied])
        row_index, bins = np.concatenate(row_index), np.concatenate(bins)
        weight, moment = np.concatenate(weights), np.concatenate(moments)
        key = row_index * points + self.grid_of_bin[bins]
        order = np.argsort(key, kind="stable")
        key, weight, moment = key[order], weight[order], moment[order]
        starts = np.flatnonzero(np.r_[True, key[1:] != key[:-1]])
        row_sizes = np.bincount(key // points, minlength=len(rows))          # pairs per row (rows are contiguous)
        row_starts = np.r_[0, np.cumsum(row_sizes)[:-1]]
        return Prepared(weight, moment / weight, starts, key[starts], row_starts, row_sizes, row_a, id_a,
                        pooled_a, totals)

    def curves(self, prepared: Prepared, k, lam) -> np.ndarray:
        """Model curves F on the grid for the parameter points (k[i], λ[i]): (i, grid points)."""
        k, lam = np.atleast_1d(np.asarray(k, dtype=np.float64)), np.atleast_1d(np.asarray(lam, dtype=np.float64))
        points, rows = len(self.grid), len(prepared.row_weight)
        out = np.empty((len(k), points))
        log_weight = np.log(prepared.weight)
        for start in range(0, len(k), CHUNK):
            part = slice(start, start + CHUNK)
            # w W(σ) scaled by the largest value of its row (only ratios within a row count): no
            # underflow to 0/0 for large k or σ far below 1
            logs = log_weight + log_weibull(prepared.sigma[None, :], k[part, None], lam[part, None])
            row_max = np.maximum.reduceat(logs, prepared.row_starts, axis=1)
            values = np.exp(logs - np.repeat(row_max, prepared.row_sizes, axis=1))
            per_key = np.add.reduceat(values, prepared.starts, axis=1)
            grid = np.zeros((values.shape[0], rows * points))
            grid[:, prepared.keys] = per_key
            cumulative = np.cumsum(grid.reshape(-1, rows, points), axis=2)
            with np.errstate(divide="ignore", invalid="ignore"):
                normalized = cumulative / cumulative[:, :, -1:]
            out[part] = np.tensordot(normalized, prepared.row_weight, axes=([1], [0]))
        return out

    def target(self, selection: Selection) -> Curve | None:
        """The crack origins of the selected IDs as target curve (an ID counted twice: its cracks twice)."""
        if not self.ids:
            return None
        return crack_curve(np.concatenate(self.cracks), self.grid, np.repeat(selection.cracks, self.crack_counts.astype(int)))

    # ---------------------------------------------------------------- pores

    def pore_contributions(self, k: float, lam: float, weighting: str) -> list[tuple[int, int, float]]:
        """(section, pore, share of the pore in the model at (k, λ)) of every pore with parts in the
        range, largest first – the candidates of the influence analysis. none: w W(σ) of the pore /
        Σ of all; cracks: its share in its ID's curve × weight of the ID (+ its share in the pooled
        curve × weight of that)."""
        prepared = self.prepare(self.everything(), weighting)
        if prepared is None:
            return []
        # w W(σ) scaled by the largest W of all parts (only ratios count): no underflow to 0/0
        top = max((float(log_weibull(p.sigma, k, lam).max()) for p in self._parts if len(p.pore)), default=0.0)
        values = [np.bincount(p.pore, weights=p.weight * np.exp(log_weibull(p.sigma, k, lam) - top))
                  if len(p.pore) else np.empty(0) for p in self._parts]
        all_total = sum(v.sum() for v in values)
        id_total = np.zeros(len(self.ids))
        for s, v in enumerate(values):
            id_total[self.section_id[s]] += v.sum()
        pores = []
        for s, v in enumerate(values):
            own = self.section_id[s]
            for pore in np.flatnonzero(v > 0):
                share = prepared.pooled_weight * v[pore] / all_total
                if prepared.id_weight[own] > 0:
                    share += prepared.id_weight[own] * v[pore] / id_total[own]
                pores.append((s, int(pore), float(share)))
        return sorted(pores, key=lambda item: -item[2])
