"""Erklär-Plots zum Fit mit wenigen, übersichtlichen Werten (künstlich).

5 Anrisse (Fatigue_crack_labeler) und 7 Poren in einem Schliff. Alle Plots gehören zusammen:
gleiche Poren P1..P7, gleiche Anrisse, gleiche σ-Achse. Schreibweise: Weibull-Form k (= n im
q fitter), Skala λ (= m).

    .venv\\Scripts\\python beispiel_fit\\erklaerung.py
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
from scipy.optimize import minimize

sys.stdout.reconfigure(encoding="utf-8")
OUT = Path(__file__).parent / "erklaerung"
OUT.mkdir(exist_ok=True)

BLUE, ORANGE, GRAY, LIGHT, TEXT = "#257de0", "#f47230", "#9c9c9c", "#e6e6e6", "#333333"
plt.rcParams.update({"font.size": 11, "axes.spines.top": True, "axes.spines.right": True,
                     "axes.edgecolor": "black", "axes.linewidth": 1.0, "axes.axisbelow": True,
                     "axes.labelcolor": TEXT, "xtick.color": TEXT,
                     "ytick.color": TEXT, "axes.grid": True, "grid.color": LIGHT, "grid.linewidth": 0.6,
                     "axes.titlelocation": "left", "axes.titlecolor": TEXT})

S_MIN, S_TOP, STEP = 0.5, 1.0, 0.05
GRID = np.linspace(S_MIN, S_TOP, 101)                     # Vergleichspunkte wie im q fitter
CLASSES = np.round(np.arange(S_MIN, S_TOP + STEP / 2, STEP), 10)   # Klassenmitten 0.50, 0.55, ..., 1.00

# ---------------------------------------------------------------- Daten -----------------------------
crack_sigma = np.array([0.60, 0.80, 0.85, 0.85, 0.90])
crack_names = [f"R{i}" for i in range(1, len(crack_sigma) + 1)]

pore_names = ["P1", "P2", "P3", "P4", "P5", "P6", "P7"]
pore_sigma = np.array([0.55, 0.60, 0.80, 0.85, 0.85, 0.90, 0.95])
pore_area = np.array([8000, 12000, 1300, 900, 780, 570, 150], dtype=float)      # µm²
pore_xpos = np.array([0.30, 0.70, 0.22, 0.48, 0.62, 0.80, 0.36])                # Lage im Schliff (schematisch)


def W(sigma, k, lam):
    """Weibull-Gewicht, auf W(1) = 1 normiert (für die Anteile egal)."""
    sigma = np.asarray(sigma, dtype=float)
    return np.expm1(-(sigma / lam) ** k) / np.expm1(-(1.0 / lam) ** k)


def contributions(k, lam, flat=False):
    w = np.ones_like(pore_sigma) if flat else W(pore_sigma, k, lam)
    b = pore_area * w
    return b / b.sum()                                   # Anteil jeder Pore an π(k, λ)


def per_class(sigma, weights):
    idx = np.round((np.asarray(sigma) - S_MIN) / STEP).astype(int)
    return np.bincount(idx, weights=weights, minlength=len(CLASSES))


def cumulative(sigma, weights, grid=GRID):
    order = np.argsort(sigma, kind="stable")
    cum = np.concatenate([[0.0], np.cumsum(np.asarray(weights)[order])])
    return cum[np.searchsorted(np.asarray(sigma)[order], grid + 1e-12, side="right")]


crack_share = np.full(len(crack_sigma), 1 / len(crack_sigma))
crack_cum = cumulative(crack_sigma, crack_share)


def rms(share):
    return float(np.sqrt(np.mean((cumulative(pore_sigma, share) - crack_cum) ** 2)))


# Fit: Raster + Nelder-Mead (wie im q fitter)
ks, lams = np.linspace(0.5, 30, 60), np.geomspace(0.3, 5, 50)
R = np.array([[rms(contributions(k, l)) for k in ks] for l in lams])
i, j = np.unravel_index(np.argmin(R), R.shape)
res = minimize(lambda x: rms(contributions(*x)) if (0.2 < x[0] < 60 and 0.05 < x[1] < 50) else 1.0,
               [ks[j], lams[i]], method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-8})
K_FIT, L_FIT = res.x
share_fit = contributions(K_FIT, L_FIT)
print(f"gefittet: k = {K_FIT:.2f}, λ = {L_FIT:.2f}, RMS = {res.fun:.2%}")
for n, s, a, c in zip(pore_names, pore_sigma, pore_area, share_fit):
    print(f"  {n}: σ = {s:.2f}  A = {a:6.0f} µm²  Anteil an π = {c:.3f}")

pages = []


def axis_sigma(a):
    a.set_xlim(S_MIN - 0.04, S_TOP + 0.04)
    a.set_xticks(CLASSES)
    a.set_xticklabels([f"{c:.2f}" for c in CLASSES])
    a.set_xlabel("relative Spannung σ")


def label_bars(a, x, y, texts, dy=0.015):
    for xi, yi, t in zip(x, y, texts):
        if t:
            a.text(xi, yi + dy, t, ha="center", va="bottom", color=TEXT, fontsize=10)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=130)
    pages.append(fig)


def names_per_class(sigma, names, values=None):
    out = [""] * len(CLASSES)
    for s, n in zip(sigma, names):
        i = int(round((s - S_MIN) / STEP))
        out[i] = n if not out[i] else out[i] + "+" + n
    if values is not None:
        out = [f"{t}\n{v:.2f}" if t else "" for t, v in zip(out, values)]
    return out


# ---------------------------------------------------------------- 1 Anrisse: Häufigkeit -------------
fig, a = plt.subplots(figsize=(8, 4.6))
h = per_class(crack_sigma, crack_share)
a.bar(CLASSES, h, STEP * 0.8, color=ORANGE)
label_bars(a, CLASSES, h, [f"{v:.1f}" if v else "" for v in h])
a.set_ylim(0, 1); a.set_ylabel("relative Häufigkeit der Anrisse")
a.set_title("1  Anrisse (Labeler): relative Häufigkeit über σ")
axis_sigma(a)
a.text(0.02, 0.95, "5 Anrisse: 0,60  0,80  0,85  0,85  0,90\njeder Anriss = 1/5 = 0,2",
       transform=a.transAxes, va="top", color=TEXT)
save(fig, "1_anrisse_haeufigkeit.png")

# ---------------------------------------------------------------- 2 Anrisse: kumuliert --------------
fig, a = plt.subplots(figsize=(8, 4.6))
a.step(GRID, crack_cum, where="post", color=ORANGE, lw=2.5)
for s in np.unique(crack_sigma):
    y = cumulative(crack_sigma, crack_share, np.array([s]))[0]
    a.plot(s, y, "o", color=ORANGE, ms=7)
    a.text(s - 0.006, y + 0.03, f"{y:.1f}", ha="right", color=TEXT)
a.set_ylim(0, 1.05); a.set_ylabel("kumulierter Anteil der Anrisse")
a.set_title("2  Anrisse kumuliert: Anteil der Anrisse mit σ ≤ s")
axis_sigma(a)
a.text(0.02, 0.95, "jede Stufe = ein Anriss (0,2)\nbei 0,85 zwei Anrisse → Stufe 0,4",
       transform=a.transAxes, va="top", color=TEXT)
save(fig, "2_anrisse_kumuliert.png")

# ---------------------------------------------------------------- 3a Poren: nur Fläche --------------
fig, a = plt.subplots(figsize=(8, 4.6))
area_share = pore_area / pore_area.sum()
h = per_class(pore_sigma, area_share)
a.bar(CLASSES, h, STEP * 0.8, color=GRAY)
label_bars(a, CLASSES, h, names_per_class(pore_sigma, pore_names, h))
a.set_ylim(0, 1); a.set_ylabel("Anteil an der Porenfläche")
a.set_title("3a  Poren: nur ihre Fläche A über σ (noch ohne Gewicht W)")
axis_sigma(a)
a.text(0.98, 0.95, "Die großen Poren P1, P2 liegen bei niedriger Spannung.\n"
       "Allein nach Fläche würden die Anrisse dort entstehen.",
       transform=a.transAxes, va="top", ha="right", color=TEXT)
save(fig, "3a_poren_flaeche.png")

# ---------------------------------------------------------------- 3 Poren: Beitrag zu π -------------
fig, a = plt.subplots(figsize=(8, 4.6))
h = per_class(pore_sigma, share_fit)
a.bar(CLASSES, h, STEP * 0.8, color=BLUE)
label_bars(a, CLASSES, h, names_per_class(pore_sigma, pore_names, h))
a.set_ylim(0, 1); a.set_ylabel("Anteil am Porenindex π(k, λ)")
a.set_title(f"3  Poren: Beitrag A·W(σ) zu π(k, λ) über σ   (k = {K_FIT:.1f}, λ = {L_FIT:.2f})")
axis_sigma(a)
a.text(0.02, 0.95, "jetzt mit Gewicht W(σ):\nhoch belastete Poren zählen viel mehr",
       transform=a.transAxes, va="top", color=TEXT)
save(fig, "3_poren_beitrag.png")

# ---------------------------------------------------------------- 4 Pareto --------------------------
fig, a = plt.subplots(figsize=(8, 4.6))
order = np.argsort(-share_fit)
x = np.arange(1, len(order) + 1)
a.bar(x, share_fit[order], 0.7, color=BLUE, label="Anteil der Pore an π")
a.plot(x, np.cumsum(share_fit[order]), color=TEXT, lw=1.8, marker="o", ms=5, label="kumuliert")
label_bars(a, x, share_fit[order], [f"{pore_names[o]}\nσ={pore_sigma[o]:.2f}" for o in order])
a.set_xticks(x); a.set_xlabel("Rang (1 = größter Beitrag)")
a.set_ylim(0, 1.08); a.set_ylabel("Anteil an π(k, λ)")
a.set_title("4  Pareto: dieselben Beiträge, nach Größe sortiert")
a.legend(frameon=False, loc="center right")
save(fig, "4_pareto.png")

# Spannungsfeld Biegung, relative Spannung (Betrag): σ = |2·y/h − 1|, Mitte 0, Rand oben und unten 1, h = 1
CMAP = LinearSegmentedColormap.from_list("blau", plt.get_cmap("Blues")(np.linspace(0.04, 0.80, 256)))
NORM = Normalize(0.0, 1.0)
# Lage im Schliff (schematisch): x und Seite (+1 = oberer Rand, −1 = unterer Rand); σ bleibt wie oben
PORE_X = [0.30, 0.70, 0.22, 0.45, 0.62, 0.80, 0.40]          # P1 .. P7
PORE_SIDE = [-1, +1, -1, +1, -1, +1, -1]
CRACK_X = [0.12, 0.85, 0.15, 0.35, 0.55]                      # R1 .. R5
CRACK_SIDE = [+1, -1, +1, -1, +1]


def y_of(s, side):
    """Höhe im Schliff (0 = unten, 1 = oben) zu einer relativen Spannung auf der gegebenen Seite."""
    return 0.5 + np.asarray(side, dtype=float) * np.asarray(s, dtype=float) / 2.0


def pore_size(area):
    return 380 * area / pore_area.max() + 14


def draw_section(a):
    """Ganzer Schliff unter Biegung mit Poren und Anrissen."""
    y = np.linspace(0, 1, 600)[:, None]
    a.imshow(np.abs(2 * y - 1), extent=(0, 1, 0, 1), origin="lower", cmap=CMAP, norm=NORM,
             aspect="auto", zorder=0)
    a.axhline(0.5, color="black", lw=1.0, ls="--", zorder=1)
    a.text(0.985, 0.505, "Mitte", ha="right", va="bottom", fontsize=9, color="black")
    a.scatter(PORE_X, y_of(pore_sigma, PORE_SIDE), s=pore_size(pore_area), color="#111111", zorder=3)
    a.scatter(CRACK_X, y_of(crack_sigma, CRACK_SIDE), marker="x", s=100, color=ORANGE, linewidths=3, zorder=4)
    for n, s, xp, side, area in zip(pore_names, pore_sigma, PORE_X, PORE_SIDE, pore_area):
        r = np.sqrt(pore_size(area) / np.pi)                  # Radius in Punkten
        a.annotate(n, (xp, y_of(s, side)), xytext=(r + 4, 0), textcoords="offset points",
                   va="center", color="#111111", fontsize=10, fontweight="bold", zorder=5)
    for n, s, xc, side in zip(crack_names, crack_sigma, CRACK_X, CRACK_SIDE):
        a.annotate(n, (xc, y_of(s, side)), xytext=(9, 0), textcoords="offset points", va="center",
                   color=ORANGE, fontsize=10, fontweight="bold", zorder=5,
                   bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.8))
    yt = np.linspace(0, 1, 9)
    a.set_yticks(yt)
    a.set_yticklabels([f"{abs(2 * v - 1):.2f}".rstrip("0").rstrip(".").replace(".", ",") for v in yt])
    a.set_xlim(0, 1); a.set_ylim(0, 1)
    a.set_xticks([]); a.grid(False)
    a.set_ylabel("relative Spannung σ")


def stress_colorbar(fig, axes=None, cax=None):
    if cax is not None:
        cb = fig.colorbar(ScalarMappable(norm=NORM, cmap=CMAP), cax=cax)
    else:
        cb = fig.colorbar(ScalarMappable(norm=NORM, cmap=CMAP), ax=axes, pad=0.03, fraction=0.06)
    cb.set_label("relative Spannung σ (Biegung)")
    cb.set_ticks([0, 0.25, 0.5, 0.75, 1])
    cb.set_ticklabels(["0 (Mitte)", "0,25", "0,5", "0,75", "1 (Rand)"])
    cb.outline.set_edgecolor("black")
    return cb


# ---------------------------------------------------------------- 5a Schliff unter Biegung ---------
fig, a = plt.subplots(figsize=(8.5, 8.5))
draw_section(a)
a.set_title("Biegung: σ = 1 am Rand, 0 in der Mitte, 1 am anderen Rand\n"
            "● Pore (Größe ∝ Fläche)   × Anrissort")
stress_colorbar(fig, a)
fig.suptitle("5a  Schliff unter Biegung (schematisch)", color=TEXT, fontsize=13, x=0.01, y=1.0, ha="left")
fig.savefig(OUT / "5a_schliff_biegung.png", dpi=130, bbox_inches="tight")
pages.append(fig)

# ---------------------------------------------------------------- 5 Wo liegt was --------------------
fig = plt.figure(figsize=(18, 6.6))
outer = fig.add_gridspec(1, 3, width_ratios=[1.2, 1.3, 1.25], wspace=0.32,
                         left=0.04, right=0.99, top=0.84, bottom=0.15)
inner = outer[0].subgridspec(1, 2, width_ratios=[1, 0.05], wspace=0.04)
a = fig.add_subplot(inner[0])
draw_section(a)
a.set_title("Schliff unter Biegung\n● Pore (Größe ∝ Fläche)   × Anrissort")
stress_colorbar(fig, cax=fig.add_subplot(inner[1])).set_label("")
gs = [None, outer[1], outer[2]]

a = fig.add_subplot(gs[1])
h = per_class(pore_sigma, share_fit)
hc = per_class(crack_sigma, crack_share)
a.bar(CLASSES - STEP * 0.2, h, STEP * 0.38, color=BLUE, label="Poren: Anteil an π")
a.bar(CLASSES + STEP * 0.2, hc, STEP * 0.38, color=ORANGE, label="Anrisse: rel. Häufigkeit")
label_bars(a, CLASSES - STEP * 0.2, h, names_per_class(pore_sigma, pore_names))
a.set_ylim(0, 1); a.set_ylabel("Anteil")
a.set_title("über σ: Poren und Anrisse nebeneinander")
axis_sigma(a); a.tick_params(axis="x", labelrotation=45)
a.legend(frameon=False, loc="upper left")

a = fig.add_subplot(gs[2])
a.bar(x, share_fit[order], 0.7, color=BLUE)
a.plot(x, np.cumsum(share_fit[order]), color=TEXT, lw=1.8, marker="o", ms=5)
label_bars(a, x, share_fit[order], [pore_names[o] for o in order])
a.set_xticks(x); a.set_xlabel("Rang (1 = größter Beitrag)")
a.set_ylim(0, 1.08); a.set_ylabel("Anteil an π(k, λ)")
a.set_title("Pareto: dieselben Poren nach Größe")
fig.suptitle("5  Wo liegt welche Pore? Gleiche Namen in allen drei Ansichten", color=TEXT, fontsize=13, x=0.01, ha="left")
fig.savefig(OUT / "5_wo_liegt_was.png", dpi=130)
pages.append(fig)

# ---------------------------------------------------------------- 6 Fit-Versuche --------------------
trials = [
    ("nur Fläche (W = 1)", None, None),
    ("k = 2,   λ = 1", 2.0, 1.0),
    ("k = 30,  λ = 1", 30.0, 1.0),
    (f"gefittet: k = {K_FIT:.1f}, λ = {L_FIT:.2f}", K_FIT, L_FIT),
]
fig, axes = plt.subplots(len(trials), 2, figsize=(13, 3.3 * len(trials)))
for row, (title, k, lam) in enumerate(trials):
    share = contributions(1, 1, flat=True) if k is None else contributions(k, lam)
    err = rms(share)
    a = axes[row, 0]
    h = per_class(pore_sigma, share)
    a.bar(CLASSES - STEP * 0.2, h, STEP * 0.38, color=BLUE, label="Poren: Anteil an π")
    a.bar(CLASSES + STEP * 0.2, hc, STEP * 0.38, color=ORANGE, label="Anrisse")
    label_bars(a, CLASSES - STEP * 0.2, h, names_per_class(pore_sigma, pore_names), dy=0.02)
    a.set_ylim(0, 1.05); a.set_ylabel("Anteil")
    a.set_title(f"6.{row + 1}  {title}")
    axis_sigma(a)
    if row == 0:
        a.legend(frameon=False, loc="upper right")
    a = axes[row, 1]
    a.step(GRID, crack_cum, where="post", color=ORANGE, lw=2.5, label="Anrisse")
    a.step(GRID, cumulative(pore_sigma, share), where="post", color=BLUE, lw=2.5, label="Poren")
    a.fill_between(GRID, crack_cum, cumulative(pore_sigma, share), step="post", color=GRAY, alpha=0.25,
                   label="Abstand")
    a.set_ylim(0, 1.05); a.set_ylabel("kumuliert")
    verdict = "passt" if err < 0.06 else "passt nicht"
    a.set_title(f"kumuliert:  RMS = {err:.0%}  → {verdict}")
    axis_sigma(a)
    if row == 0:
        a.legend(frameon=False, loc="upper left")
fig.suptitle("6  Fit: k und λ werden verändert, bis die blaue Kurve auf der orangen liegt",
             color=TEXT, fontsize=13, x=0.01, ha="left")
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(OUT / "6_fit_versuche.png", dpi=130)
pages.append(fig)

# ---------------------------------------------------------------- 7 RMS-Karte -----------------------
fig, a = plt.subplots(figsize=(8, 5.4))
cs = a.contourf(ks, lams, R, levels=np.linspace(0, 0.4, 21), cmap="Blues_r", extend="max")
fig.colorbar(cs, ax=a, label="RMS-Abstand der kumulierten Kurven").outline.set_edgecolor("black")
a.set_yscale("log")
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
a.yaxis.set_major_locator(FixedLocator([0.3, 0.5, 0.8, 1, 2, 3, 5]))
a.yaxis.set_minor_locator(NullLocator())
a.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",")))
for title, k, lam in trials[1:]:
    fitted = k == K_FIT
    a.plot(k, lam, "o", color="white" if fitted else ORANGE, ms=9, mec=TEXT, clip_on=False)
    a.annotate(title, (k, lam), xytext=(-8 if k > 20 else 8, 8), textcoords="offset points",
               ha="right" if k > 20 else "left", color="white" if fitted else TEXT)
a.set_xlabel("Form k"); a.set_ylabel("Skala λ (log)")
a.set_title("7  Die Suche: RMS für jedes (k, λ), das Minimum ist der Fit")
a.grid(False)
save(fig, "7_rms_karte.png")

with PdfPages(OUT / "erklaerung_fit.pdf") as pdf:
    for f in pages:
        pdf.savefig(f)
print("geschrieben nach", OUT)
