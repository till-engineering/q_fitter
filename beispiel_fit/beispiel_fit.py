"""Erklär-Beispiel zum Fit (künstliche Daten, ein Schliff).

Poren mit Fläche und Spannung werden erfunden, Anrisse mit einem bekannten (n, m) aus ihnen gezogen,
dann wird (n, m) wie im q fitter gefittet (kumulierte Kurven über σ, RMS, Raster + Nelder-Mead).

    .venv\\Scripts\\python beispiel_fit\\beispiel_fit.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize

OUT = Path(__file__).parent
S_MIN, S_TOP = 0.5, 1.0
GRID = np.linspace(S_MIN, S_TOP, 101)
N_TRUE, M_TRUE = 6.0, 0.9
N_CRACKS = 40

BLUE, ORANGE, GRAY, TEXT = "#257de0", "#f47230", "#9c9c9c", "#333333"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": GRAY, "axes.labelcolor": TEXT, "xtick.color": TEXT,
                     "ytick.color": TEXT, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})

rng = np.random.default_rng(3)

# --- ein Schliff: 60 Poren, große Flächen eher innen (niedriges σ), wenige außen (hohes σ) ---
n_pores = 60
sigma_pore = np.clip(0.5 + 0.5 * rng.beta(1.3, 1.6, n_pores), 0.5, 1.0)
area_pore = rng.lognormal(mean=np.log(800), sigma=1.0, size=n_pores)          # µm²
# jede Pore in Teile zerlegt, die über einen kleinen σ-Bereich streuen (wie pore_stress: area)
parts_sigma, parts_area, parts_pore = [], [], []
for p in range(n_pores):
    k = 20
    s = np.clip(sigma_pore[p] + rng.normal(0, 0.015, k), S_MIN, S_TOP)
    parts_sigma.append(s); parts_area.append(np.full(k, area_pore[p] / k)); parts_pore.append(np.full(k, p))
parts_sigma = np.concatenate(parts_sigma); parts_area = np.concatenate(parts_area)
parts_pore = np.concatenate(parts_pore)


def W(sigma, n, m):
    return -np.expm1(-(np.asarray(sigma, dtype=float) / m) ** n)     # 1 - exp(-x), stabil für kleine x


def model_curve(n, m):
    """F_θ(s): Anteil von Σ A·W der Teile mit σ <= s."""
    b = parts_area * W(parts_sigma, n, m)
    order = np.argsort(parts_sigma)
    cum = np.concatenate([[0.0], np.cumsum(b[order])])
    return cum[np.searchsorted(parts_sigma[order], GRID, side="right")] / b.sum()


# --- Anrisse: Ort = Porenteil, gezogen mit Wahrscheinlichkeit ∝ A·W(σ) beim wahren (n, m) ---
p_true = parts_area * W(parts_sigma, N_TRUE, M_TRUE)
crack_idx = rng.choice(len(parts_sigma), size=N_CRACKS, p=p_true / p_true.sum())
sigma_crack = np.sort(parts_sigma[crack_idx])
crack_curve = np.searchsorted(sigma_crack, GRID, side="right") / N_CRACKS


def rms(n, m):
    return np.sqrt(np.mean((model_curve(n, m) - crack_curve) ** 2))


# --- Fit: Raster, dann Nelder-Mead ---
ns, ms = np.linspace(1, 30, 59), np.geomspace(0.3, 5, 40)
R = np.array([[rms(n, m) for n in ns] for m in ms])
i, j = np.unravel_index(np.argmin(R), R.shape)
res = minimize(lambda x: rms(*x) if (x[0] > 0.5 and x[1] > 0.05) else 1.0,
               [ns[j], ms[i]], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-6})
N_FIT, M_FIT = res.x
RMS_FIT = res.fun
print(f"wahr: n = {N_TRUE}, m = {M_TRUE}   gefittet: n = {N_FIT:.2f}, m = {M_FIT:.2f}   RMS = {RMS_FIT:.3%}")

# =====================================================================================
# Bild 1: der Weg vom Porenbild zum Fit
# =====================================================================================
bins = np.linspace(S_MIN, S_TOP, 11)
centers = 0.5 * (bins[:-1] + bins[1:]); width = bins[1] - bins[0]

area_hist = np.histogram(parts_sigma, bins, weights=parts_area)[0]
contrib_hist = np.histogram(parts_sigma, bins, weights=parts_area * W(parts_sigma, N_FIT, M_FIT))[0]
crack_hist = np.histogram(sigma_crack, bins)[0]

fig, ax = plt.subplots(2, 2, figsize=(13, 9.2))
fig.suptitle("Wie der Fit zusammenhängt – künstliches Beispiel, ein Schliff "
             f"({n_pores} Poren, {N_CRACKS} Anrisse)", fontsize=13, color=TEXT)

# A: Porenfläche über σ
a = ax[0, 0]
a.bar(centers, 100 * area_hist / area_hist.sum(), width * 0.92, color=GRAY)
a.set_title("① Was im Schliff ist: Porenfläche über σ", loc="left", color=TEXT)
a.set_xlabel("relative Spannung σ"); a.set_ylabel("Anteil der Porenfläche (%)")
a.text(0.02, 0.97, "fest, aus dem Bild\n(Fläche A und σ jeder Pore)", transform=a.transAxes,
       ha="left", va="top", color=TEXT)
a.set_ylim(0, 1.3 * a.get_ylim()[1])

# B: W(σ)
a = ax[0, 1]
s = np.linspace(0, 1, 300)
a.plot(s, W(s, 1, 50) / W(1, 1, 50), color=GRAY, lw=1.5, ls="--", label="n = 1 (fast linear)")
a.plot(s, W(s, 20, 50) / W(1, 20, 50), color=GRAY, lw=1.5, ls=":", label="n = 20 (nur ganz außen)")
a.plot(s, W(s, N_FIT, M_FIT) / W(1, N_FIT, M_FIT), color=BLUE, lw=2.5,
       label=f"gefittet: n = {N_FIT:.1f}, m = {M_FIT:.2f}")
a.axvspan(0, S_MIN, color="#f3f3f3", zorder=0)
a.set_title("② Was gefittet wird: Gewicht W(σ) – Anrissneigung je µm² Pore", loc="left", color=TEXT)
a.set_xlabel("relative Spannung σ"); a.set_ylabel("W(σ), auf W(1) = 1 normiert")
a.legend(frameon=False, loc="upper left")

# C: Beitrag zu Φ vs Anrisse je σ-Klasse
a = ax[1, 0]
a.bar(centers - width * 0.22, 100 * contrib_hist / contrib_hist.sum(), width * 0.42, color=BLUE,
      label="Anteil am Porenindex Φ  (Σ A·W(σ))")
a.bar(centers + width * 0.22, 100 * crack_hist / crack_hist.sum(), width * 0.42, color=ORANGE,
      label="Anteil der Anrisse (Labeler)")
a.set_title("③ Ergebnis: ① × ② verteilt sich über σ wie die Anrisse", loc="left", color=TEXT)
a.set_xlabel("relative Spannung σ"); a.set_ylabel("Anteil je σ-Klasse (%)")
a.legend(frameon=False, loc="upper left")

# D: kumuliert – das, was der Fit wirklich vergleicht
a = ax[1, 1]
a.step(GRID, 100 * crack_curve, where="post", color=ORANGE, lw=2.5, label=f"Anrisse (Treppe, {N_CRACKS} Stück)")
a.plot(GRID, 100 * model_curve(1e-6, 50), color=GRAY, lw=1.5, ls="--",
       label=f"nur Fläche, W = konst.  (RMS {rms(1e-6, 50):.0%})")
a.plot(GRID, 100 * model_curve(20, 50), color=GRAY, lw=1.5, ls=":",
       label=f"n = 20  (RMS {rms(20, 50):.0%})")
a.plot(GRID, 100 * model_curve(N_FIT, M_FIT), color=BLUE, lw=2.5,
       label=f"Poren, gefittet  (RMS {RMS_FIT:.1%})")
a.set_title("④ Was der Fit vergleicht: kumuliert über σ", loc="left", color=TEXT)
a.set_xlabel("relative Spannung σ"); a.set_ylabel("kumulierter Anteil (%)")
a.set_ylim(0, 102)
a.legend(frameon=False, loc="upper left")

fig.tight_layout(rect=(0, 0, 1, 0.96))
fig.savefig(OUT / "1_zusammenhang.png", dpi=130)

# =====================================================================================
# Bild 2: dieselben Beiträge – einmal nach Rang (Pareto), einmal nach σ (Fit)
# =====================================================================================
contrib_pore = np.bincount(parts_pore, weights=parts_area * W(parts_sigma, N_FIT, M_FIT), minlength=n_pores)
share = 100 * contrib_pore / contrib_pore.sum()
by_rank = np.argsort(-share)
by_sigma = np.argsort(sigma_pore)
top = 20

fig, ax = plt.subplots(2, 2, figsize=(13, 8.4), gridspec_kw={"height_ratios": [1, 1]})
fig.suptitle("Dieselben Beiträge A·W(σ) der Poren – nur anders sortiert", fontsize=13, color=TEXT)

a = ax[0, 0]
a.bar(np.arange(1, top + 1), share[by_rank[:top]], 0.8, color=BLUE)
a.set_title("Pareto: Poren nach Beitrag sortiert", loc="left", color=TEXT)
a.set_xlabel("Rang der Pore (1 = größter Beitrag)"); a.set_ylabel("Anteil an Φ (%)")
a.set_xticks(np.arange(1, top + 1))

a = ax[1, 0]
a.plot(np.arange(0, n_pores + 1), np.concatenate([[0], np.cumsum(share[by_rank])]), color=BLUE, lw=2, marker="o", ms=3)
a.set_xlim(0, top + 0.5); a.set_ylim(0, 102); a.set_xticks(np.arange(0, top + 1, 2))
a.set_title("kumuliert über den Rang → „wie konzentriert?“", loc="left", color=TEXT)
a.set_xlabel("Anzahl der größten Poren"); a.set_ylabel("kumulierter Anteil an Φ (%)")
a.text(0.97, 0.08, "wird NICHT mit den Anrissen verglichen", transform=a.transAxes, ha="right", color=TEXT)

a = ax[0, 1]
a.vlines(sigma_pore, 0, share, color=BLUE, lw=2)
for r, p in enumerate(by_rank[:5], start=1):
    a.annotate(str(r), (sigma_pore[p], share[p]), xytext=(0, 3), textcoords="offset points",
               ha="center", color=TEXT, fontsize=9)
a.set_xlim(S_MIN - 0.01, S_TOP + 0.01)
a.set_title("dieselben Poren nach σ aufgetragen (Zahl = Rang im Pareto)", loc="left", color=TEXT)
a.set_xlabel("relative Spannung σ der Pore"); a.set_ylabel("Anteil an Φ (%)")

a = ax[1, 1]
a.step(GRID, 100 * crack_curve, where="post", color=ORANGE, lw=2.5, label="Anrisse (Labeler)")
a.plot(GRID, 100 * model_curve(N_FIT, M_FIT), color=BLUE, lw=2.5, label="Poren: Σ A·W(σ) bis σ")
a.set_ylim(0, 102)
a.set_title("kumuliert über σ → „bei welcher Spannung?“", loc="left", color=TEXT)
a.set_xlabel("relative Spannung σ"); a.set_ylabel("kumulierter Anteil (%)")
a.legend(frameon=False, loc="upper left")
a.text(0.97, 0.08, "DAS wird an die Anrisse gefittet", transform=a.transAxes, ha="right", color=TEXT)

fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(OUT / "2_pareto_vs_sigma.png", dpi=130)
print("geschrieben:", OUT / "1_zusammenhang.png", OUT / "2_pareto_vs_sigma.png")
