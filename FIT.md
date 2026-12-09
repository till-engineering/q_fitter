# Fit der Weibull-Parameter n, m an gemessene Risskurven

Code: `q_fitter/model.py` (W), `q_fitter/pool.py` (Daten und Modellkurve), `q_fitter/fit.py` (Suche),
`q_fitter/fitplot.py` (Panel). Einstellungen: `config.yaml` → `weibull` und `fit`.

## Modell

Jedes Porenteil $k$ (Fläche bzw. Gewicht $w_k$, relative Spannung $\sigma_k$ aus dem Spannungsfeld,
Teile nach der gewählten Porenspannung, [PORENSPANNUNG.md](PORENSPANNUNG.md)) trägt

$$B_k = w_k \cdot W(\sigma_k),\qquad
W(\sigma) = \frac{1-\exp\!\left[-\left(\dfrac{\sigma}{m}\right)^{n}\right]}{1-\exp\!\left[-\left(\dfrac{1}{m}\right)^{n}\right]}$$

bei. $W$ ist die Weibull-Verteilungsfunktion, auf $W(1) = 1$ skaliert; $W(0) = 0$, $W$ steigt mit
$\sigma$. $n$ ist die Form, $m$ die Skala:

- $m \gg 1$: $W(\sigma) \approx \sigma^n$ (das frühere $g^q$ mit $q = n$),
- kleines $m$: $W$ sättigt, alle hoch belasteten Teile zählen etwa gleich.

Der Beitrag einer Pore ist die Summe ihrer Teile, $\Phi = \sum B / A_\text{Probe}$.

**Modellkurve.** Die Anrisse verteilen sich über die Spannung wie $\sum B$ aller Poren. Für $(n, m)$
ist die Modellkurve der Anteil von $\sum B$ bei einer Spannung $\le s$, gezählt nur im Bereich
$[\sigma_\min, \sigma_\text{top}]$:

$$F_{n,m}(s) = \frac{\sum_{\sigma_k \le s} w_k\, W(\sigma_k)}{\sum_{\sigma_\min \le \sigma_k \le \sigma_\text{top}} w_k\, W(\sigma_k)}$$

Jeder Anriss zählt einmal. Wie die IDs in der Modellkurve zählen, legt `fit.weight` fest:

**`weight: none`** (alle Poren in einen Topf): die Formel oben über alle Poren aller Schnitte aller
IDs. Eine ID zählt mit ihrer Porenmenge, also auch mit der Zahl ihrer Schnitte. Richtig, wenn alle
Proben aus derselben Grundgesamtheit stammen (gleicher Werkstoff, gleicher Prozess).

**`weight: cracks`** (jede ID mit der Zahl ihrer Anrisse): Die Anrisse einer Probe entstehen an
**ihren** Poren. Jede ID bekommt ihre eigene Porenkurve $F_\text{ID}$ (ihre Schnitte zusammen, auf
100 % normiert), gewichtet mit der Zahl ihrer Anrisse $k_\text{ID}$ in $[\sigma_\min, \sigma_\text{top}]$:

$$F_{n,m}(s) = \frac{\sum_\text{ID} k_\text{ID}\, F_{\text{ID}}(s)}{\sum_\text{ID} k_\text{ID}}$$

- Anriss- und Porenkurve setzen sich dann aus denselben Proben in denselben Anteilen zusammen:
  eine ID mit 20 Anrissen zählt in beiden 20-mal, eine mit 2 Anrissen 2-mal.
- Die Zahl der Schnitte einer ID ändert ihr Gewicht nicht; mehr Schnitte machen nur ihre Kurve genauer.
- IDs ohne Anrisse im Bereich zählen nicht (sie sagen nichts darüber, wo Anrisse entstehen).
- Eine ID mit Anrissen, aber ohne Poren im Bereich (z. B. ohne Porenergebnisse), bekommt statt
  einer eigenen Kurve die Kurve aller Poren zusammen.
- Mit `target: formula` werden die Anrisse aus `input/cracks` nur als Gewichte genommen.
- Rechenzeit: eine Kurve je ID statt einer, der Fit dauert entsprechend länger.

Zieht die Stabilitätsanalyse eine ID doppelt, zählt sie in beiden Kurven doppelt.

## Ziel

`fit.target`:

- `cracks`: die Anrissorte aus `input/cracks`, $\sigma$ am Riss aus dem Spannungsfeld des Projekts
  (`input.stress_field`); Zielkurve = Anteil der Risse mit $\sigma \le s$ (Treppe). Auch Risse von
  IDs ohne Porenergebnisse zählen. Nicht verwendet werden Risse ohne Lage (kein Probenrahmen im
  Labeler) und Risse außerhalb $[\sigma_\min, \sigma_\text{top}]$; das Panel nennt deren Zahl.
- `formula`: Kurven aus `fit.curves` (z. B. die kubische Trendlinie aus Excel), Formel in `x` (oder
  `sigma`); erlaubt sind `^`, `²`, `³`, `x3` (Excel verliert die Hochstellung), `3x`, Dezimalkomma,
  ein führendes `y =` und NumPy-Funktionen. Jede Kurve bekommt ihr eigenes $(n, m)$.

## Nur so weit, wie das Spannungsfeld reicht

Erreicht ein FEM-Feld am Rand nur z. B. 0,98, gibt es darüber keine Poren. Verglichen wird deshalb
nur bis $\sigma_\text{top} = \min(\sigma_\max,\ \text{höchste Spannung des Feldes})$, und **beide**
Kurven sind auf diesen Bereich bedingt: die gemessene Kurve wird auf 0 % bei $\sigma_\min$ und 100 % bei
$\sigma_\text{top}$ skaliert, das Modell zählt nur Poren in $[\sigma_\min, \sigma_\text{top}]$.

## Suche

Pro Kurve das $(n, m)$ mit dem kleinsten

$$\mathrm{RMS}(n, m) = \sqrt{\tfrac{1}{N}\sum_j \big(F_{n,m}(s_j) - C(s_j)\big)^2}$$

auf `fit.points` gleichmäßig verteilten Spannungen $s_j$:

1. **Raster:** `fit.scan` Punkte je freiem Parameter über seinen Bereich (`weibull.<p>.min/max`,
   bei `log: true` gleichmäßig in $\log_{10}$), alle Kombinationen.
2. **Verfeinerung:** Nelder-Mead (scipy) vom besten Rasterpunkt aus, in Koordinaten, in denen jeder
   freie Parameter über seinen Bereich von 0 bis 1 läuft, auf den Bereich begrenzt, neu gestartet,
   solange es sich verbessert. Ein Simplex folgt dem langen, schrägen Tal, das $n$ und $m$ gemeinsam
   bilden.

`weibull.<p>.fixed: <Zahl>` hält einen Parameter fest (dann eindimensionale Suche); sind beide fest,
wird nur der RMS angezeigt.

**Dieselbe Suche** (`Fitter.fit_selection`) läuft im Fenster, in jedem Lauf der Stabilitätsanalyse
und in der Einflussanalyse, nur mit anderen Daten.

## Ist das Ergebnis bestimmt?

$n$ und $m$ lassen sich nur beide bestimmen, wenn der Übergang der Weibull-Kurve im Bereich
$[\sigma_\min, \sigma_\text{top}]$ liegt (etwa $m$ zwischen 0,5 und 1). Sonst:

| Lage von $m$ | Verhalten in 0,5 … 1 | bestimmbar |
|---|---|---|
| $m \gg 1$ | $W \approx \sigma^n$ | nur $n$ |
| $m \ll 0{,}5$ | $W \approx 1$ | keiner |
| dazwischen | Übergang sichtbar | beide, aber gekoppelt |

Das Programm meldet deshalb:

- **„at the edge of its range“:** das Minimum liegt am Rand des Bereichs → Bereich vergrößern.
- **„not determined by the data“:** der Parameter lässt sich (der andere festgehalten) bis an ein
  Ende seines Bereichs schieben, ohne dass der RMS um mehr als 0,01 %-Punkte steigt. Sein Wert ist
  dann bedeutungslos (typisch: $m$, wenn $W \approx \sigma^n$).
- Die **RMS-Karte** im Panel (Linien bei 1,1 / 1,5 / 2 × Minimum): ein langes Tal heißt, $n$ und $m$
  ersetzen sich gegenseitig.

Die Streuung der Parameter zeigt `stability_main.py` (Bootstrap, Weglassen), welche ID und welche
Pore sie bestimmen, die Einflussanalyse dort (Pareto-Plots).

## Rechengenauigkeit

- $W$ ist an den Rändern stabil gerechnet: $\log(1 - e^{-x})$ als $\log x$ für winzige $x$ (großes
  $m$), als 0 für riesige $x$ (kleines $m$).
- Die Porenteile (bei `area` jedes Pixel) werden einmal in feine Klassen sortiert: 32 je
  Intervall des Vergleichsgitters, genau an ihm ausgerichtet, je Klasse $\sum w$ und $\sum w\sigma$.
  $W$ wird am gewichteten Mittel der Klasse genommen. Ein Teil wird also an genau denselben
  Gitterpunkten gezählt wie ohne Klassen; der Fehler durch die Krümmung von $W$ innerhalb einer Klasse
  liegt unter $10^{-5}$ eines Beitrags. Geprüft gegen die Summe über jedes Teil:
  `tests/test_pool.py` (Abweichung $< 10^{-6}$).

## Panel

- links: die Kurven (gestrichelt), das Modell beim gefitteten $(n, m)$ (gleiche Farbe), das Modell bei
  $(n, m)$ der Regler (schwarz), die Anrisse aus `input/cracks` (graue Treppe)
- rechts: RMS über $(n, m)$ als Karte (ein freier Parameter: Linie), gefittete Punkte, Reglerstellung
  als Kreuz
- „→ fit“ setzt die Regler auf das gefittete $(n, m)$ der gewählten Kurve
- „Save plots“ schreibt neben `fit.png` die beiden verglichenen Verteilungen als `fit_curves.xlsx`
  (Blätter Curves, Cracks, Fit; `stability_main.py` hängt dieselben Blätter an seine Excel an)

## Grenzen

- Eine kubische Trendlinie ist schon geglättet; ein RMS von 1–3 % ist kein schlechter Fit.
- Nur die Form zählt, nicht die Zahl der Anrisse. Bei wenigen Rissen (Treppe mit Stufen von
  $1/N$) ist vor allem $m$ kaum bestimmbar.
- Das Modell kennt nur die Poren in den Schliffen im Input; Kurve und Poren sollten aus derselben
  Probengruppe stammen.

Prüfung: `.venv\Scripts\python -m pytest tests` (u. a. Kurven aus bekanntem $(n, m)$ werden
wiedergefunden, auch mit festem $m$ und bei einem Feld, das nur 0,98 erreicht).
