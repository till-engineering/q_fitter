# q fitter

Shows for every ID **one plot**: on the left a compact Pareto of the **critical pores** of every
section of the ID, **overlaid** (contributions A·W(σ) to Φ), on the right the straightened pictures
of **all sections of the ID**, as large as the window allows. On top **one control per Weibull
parameter** (n, m) for all IDs. All crack origins of the ID from the Fatigue_crack_labeler are drawn
on every section as cyan rings with a cross (C1, C2, …) at their ξ / ζ.

**Model.** A pore part with area w at the relative stress σ (from the stress field) contributes

    w · W(σ),   W(σ) = (1 - exp(-(σ/m)^n)) / (1 - exp(-(1/m)^n))

(Weibull distribution function scaled to W(1) = 1; for large m W = σ^n, the former g^q with q = n).
n and m are fitted to the measured crack origins ([FIT.md](FIT.md), German).

- Sections are lettered A, B, C, … (colour = section, also the frame of its picture).
- Pareto: x = rank of the pore **in its own section**. At every rank one bar per section side by
  side, always in the order A, B, C, … (at rank 1 the largest pore of A, of B, of C). A bar is the
  share of the pore in Σ A·W(σ) of **its** section; inner-zone pores hatched; one cumulative line
  per section.
- On every picture its `numbered` largest pores are numbered with their rank (= position on the x
  axis; `picture_labels: pore` shows the pore number of Pore_Detection instead); the `red_top` largest (default 5) in red.
- Pareto title: n, m and Φ of the ID = Σ A·W(σ) of all sections / Σ sample area of all sections.
  Below each picture: Φ of the section, top 5 / top N share, field, picture source, pore stress method.
- Layout: the pictures get the room first (grid chosen automatically, at most `max_height_ratio`
  of the visible height), the Pareto takes the rest (at least `pareto_min_px` / `pareto_min_share`).

## Installation (once)

```powershell
.venv\Scripts\python -m pip install -r requirements.txt
```

## Start

```powershell
.venv\Scripts\python main.py
```

All settings are in `config.yaml` (ranges, start values and fixing of n and m, fit, number of bars,
plot size).

Tests: `.venv\Scripts\python -m pytest tests` (about 1.5 min; nothing read from `input/`). Besides the
unit tests, `tests/test_end_to_end.py` writes a synthetic project in the real file formats
(`tests/synthetic_project.py`: labels.tif, images.json, crack Excel, stress fields, with special cases
such as missing frames, an ID without pore results, a section with another field) whose cracks are
drawn from the pores with known n, m, and runs everything on it: loading, the fit (must find n, m
again), `stability_main.py`, the window with "Save plots" and the geometry check.

Layout check without window: `.venv\Scripts\python test_data\render_plots.py [n] [m] [method]` renders
every ID at three widths to `test_data/rendered/` and reports cut-off or overlapping parts.

## Fit of n, m (panel "Fit", button "→ fit")

The target is the cumulated frequency of the crack origins over the relative stress σ (0 % at the
mean stress 0.5 to 100 % at the full stress 1): the crack origins in `input/cracks` directly
(`fit.target: cracks`) or curves entered as formulas in `config.yaml` `fit.curves` (e.g. the cubic
trend line from Excel: `y = -1600x^3 + 3600x^2 - 2400x + 500`). Fitted is the (n, m) at which the
cumulated Σ A·W(σ) of the pores over σ comes closest to it (least squares): scan over the ranges in
`config.yaml` `weibull`, then Nelder-Mead. A parameter can be fixed there (`weibull.m.fixed: 0.8`).
How the IDs count (`fit.weight`): `none` = all pores of all IDs pooled; `cracks` = the pore curve of
every ID counts as often as the ID has cracks (its cracks are compared with its own pores, the
number of sections does not matter). The panel shows the curves, the model at the fitted (n, m)
and at the controls, and the RMS distance as a map over (n, m) – a long valley means n and m replace
each other. The fit reports a parameter **at the edge of its range** and one **not determined by the
data** (e.g. m when W = σ^n fits as well). Maths and limits: [FIT.md](FIT.md) (German).

## Stability and influence (no window)

`.venv\Scripts\python stability_main.py`, settings in `stability.yaml`:

- **runs**: the data is drawn again many times (bootstrap or leaving out a share; by ID, by section
  or both) and n, m fitted every time → spread / confidence interval of n and m.
- **influence**: every ID and the `influence.pores` largest pores are left out one by one and n, m
  fitted again → Paretos of which ID and which pore determine n and m most.

Every fit is the same code as the fit in the window. Writes `output/stability/` (Excel with sheets
Summary, Runs, Influence IDs, Influence pores, Settings, and Curves, Cracks, Fit as below; PNGs).

## Saved distributions

"Save plots" writes, besides the PNGs of the IDs and `fit.png`, the two distributions that are compared
(at the pore stress shown); `stability_main.py` writes the same for the fit of all data (`<name>_distribution_*.png`,
sheets in its Excel). With "without IDs" checked next to the button, "Save plots" skips the PNGs of the
IDs (sections) and writes only `fit.png` and the files below:

- `distribution_model.png`, `distribution_cracks.png`, `distribution_both.png`: the model alone, the
  cracks alone, both together, same axes; left cumulated (what is fitted), right share per σ class
  (`fit.bins` classes). At the fitted k, λ.
- `distribution_sliders.png` (window only): the cracks with the model at the k, λ of the sliders (black,
  with its RMS) and the fitted model for comparison, same axes.
- `fit_curves.xlsx`:
  - **Curves**: on the comparison grid σ (`fit.points` from `sigma_min` to `sigma_top`) the measured
    curve(s), the model F(σ) at the fitted k, λ and (window only) at the sliders, cumulated in %.
  - **Cracks**: every crack origin (ID, crack, ξ, ζ, σ), whether it is in the compared σ range, the
    measured step (share of the used cracks with σ ≤ its σ) and the model at its σ.
  - **Fit**: k, λ, RMS, edge / not determined notes and the settings of the comparison.

## Input (drag the program outputs in)

```
input/
├── pores/            Pore_Detection: the <ID>_results folders as written by the program
│   ├── S001_results/ images.json + <ID>_<image>/labels.tif (+ the rest, not needed)
│   └── …
├── cracks/           Fatigue_crack_labeler: the <ID>_results folders (or only <ID>_cracks.xlsx)
│   ├── S001_results/S001_cracks.xlsx      sheet "Cracks": xi, zeta per crack
│   └── …
└── stress_fields/    stress field YAMLs (same files as in Pore_Detection/stress_fields)
```

- The ID connects both: `S001_results` (pores) ↔ `S001_cracks.xlsx` (cracks).
- Every crack of an ID is drawn on every section of the ID (at the same ξ, ζ).
- **One stress field for the project** (`config.yaml` `input.stress_field`): σ of every pore and every
  crack. Cracks of an ID without pore results are used in the fit too (shown as "only its cracks").
  A section whose Pore_Detection run used another field (images.json) is computed with the project
  field and marked in orange.
- A·W(σ) is computed for any n, m from `labels.tif`, the sample frame and the project stress field,
  with the `pore_stress` of the run (images.json); the pore parts and their stresses are
  identical to Pore_Detection (checked: `test_data/check_contributions.py`).
- **Pore stress** (switch in the window, start value `stress.pore_stress` in `config.yaml`): how the
  stress of a pore is taken – `run` (as in the Pore_Detection run), `area` (every pixel with its own
  stress), `centroid` (stress at the centroid, per zone), `max` (highest stress, per zone) or `mean`
  (stress averaged over the whole pore; only in q fitter, not in Pore_Detection).
  The methods with their maths: [PORENSPANNUNG.md](PORENSPANNUNG.md).
- The sample picture is taken from the original image (path in images.json). If it is not
  found (other computer), a picture is made from the masks of the results (pores dark).
- Sections without sample frame or without pore_index are listed with the reason.

## Assumptions

What the method assumes without saying (pores cause the cracks, the sections stand for the sample,
one stress field, comparable samples, …), what follows from it and how to check it:
[ANNAHMEN.md](ANNAHMEN.md) (German). Read it before drawing conclusions from n and m.

## Code

| file | content |
|---|---|
| `q_fitter/config.py` | reading and checking `config.yaml`, parameter ranges |
| `q_fitter/files.py` | reading the JSON tables and images of the other programs |
| `q_fitter/data.py` | loading IDs, sections, pore parts (σ per part), cracks |
| `q_fitter/stress.py` | stress fields (formula or grid) |
| `q_fitter/model.py` | W(σ) |
| `q_fitter/curves.py` | target curves (formulas, crack origins) |
| `q_fitter/pool.py` | data of the fit and the model curve, selections (draws, leaving out) |
| `q_fitter/fit.py` | the search for n, m – used by window, stability and influence |
| `q_fitter/stability.py` | draws, runs, influence (leave one out) |
| `q_fitter/plot.py`, `fitplot.py`, `window.py` | window and its plots |
| `q_fitter/stabilityplot.py` | plots of the stability analysis |
| `q_fitter/geometry*.py` | geometry check |

## Geometry check (standalone)

`.venv\Scripts\python geometry_main.py` opens its own window: for every ID the sample frames of
all fracture surfaces (labeler) and all sections (Pore_Detection) side by side in µm and in
relative ξ / ζ, with the outlines of the samples, the deviations from the median of the ID and the
error in µm of every crack position caused by working in relative coordinates. "Save report"
writes `output/geometry/`. For the outlines of the fracture surfaces drag the whole labeler
`<ID>_results` folder into `input/cracks` (images.json, frames.json, `<image>/roi_mask.tif`), not only
the Excel. Explanation (German): [GEOMETRIE.md](GEOMETRIE.md). Settings: `geometry` in `config.yaml`.

## Test data

`input/` holds synthetic test data, made with `test_data/`: synthetic images (`test_data/source_images/`)
processed by Pore_Detection (`test_data/run_pore_detection.py`) and crack reports in the format of
the labeler (`test_data/make_cracks.py`). Fits on them say nothing about real samples. Replace the
contents of `input/` with real data.
