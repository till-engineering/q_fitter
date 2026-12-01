# Porenspannung: wie die Spannung einer Pore in A·W(σ) eingeht

Dieses Dokument beschreibt, wie der q fitter für jede Pore einen Beitrag $B_i$ zum Porenindex
$\Phi$ berechnet, und die vier umschaltbaren Methoden (`area`, `centroid`, `max`, `mean`).
Die Auswahl erfolgt im Fenster („Pore stress“), der Startwert steht in `config.yaml` unter
`stress.pore_stress`. Code: `q_fitter/data.py` (`load_image`, `_parts`, `Image.contributions`),
das Modell $W$: `q_fitter/model.py`, [FIT.md](FIT.md).

**Die Beiträge $B_i$ werden pro Schnitt berechnet** (ein Unterordner `<ID>_results/<Bild>/`). Das
Pareto und $\Phi$ im Fenster fassen dann **alle Schnitte einer ID** zusammen (Abschnitt 5). Die
ID-Zusammenfassung von Pore_Detection (`id_values.json`, `<ID>_results.xlsx`, `plots/` auf ID-Ebene)
wird nicht gelesen.

---

## 1. Bezeichnungen

| Zeichen | Bedeutung |
|---|---|
| $i$ | Pore (Nummer aus `labels.tif`) |
| $p$ | Pixel |
| $P_i$ | Menge der Pixel von Pore $i$ |
| $A_i = \lvert P_i \rvert \cdot 1\,\mathrm{px}^2$ | Fläche von Pore $i$ |
| $\xi_p,\ \zeta_p$ | Lage des Pixels im Probenrahmen: $\xi$ entlang der Probe, $\zeta$ über die Dicke ($0$ innen, $1$ außen) |
| $\sigma(\xi,\zeta)$ | relative Spannung aus dem Spannungsfeld |
| $\sigma_p = \sigma(\xi_p, \zeta_p)$ | Spannung am Pixel $p$ |
| $W(\sigma)$ | Weibull-Gewicht, $W(\sigma) = \dfrac{1-\exp[-(\sigma/m)^n]}{1-\exp[-(1/m)^n]}$ (Regler $n$, $m$) |
| $A_\mathrm{Probe}$ | Probenfläche des Schnitts (`sample_area_outer_px2 + sample_area_inner_px2`) |

## 2. Von der Pore zur Spannung am Pixel

**Lage im Probenrahmen.** Für jedes Porenpixel (Zeile $r$, Spalte $c$) wird mit Rahmenursprung
$(o_y, o_x)$, Rahmenwinkel und den Achsen $\mathbf{e}_x$, $\mathbf{e}_z$ gerechnet:

$$
x_p = (c - o_x)\,e_{x,x} + (r - o_y)\,e_{x,y}, \qquad
z_p = (c - o_x)\,e_{z,x} + (r - o_y)\,e_{z,y}
$$

$$
\xi_p = \mathrm{clip}\!\left(\frac{x_p}{L},\,0,\,1\right), \qquad
\zeta_p = \mathrm{clip}\!\left(\frac{z_p}{T},\,0,\,1\right)
$$

mit Rahmenlänge $L$ und Rahmendicke $T$ (aus `images.json`).

**Spannungsfeld.** $\sigma(\xi,\zeta)$ ist eine Formel aus `input/stress_fields/<feld>.yaml`, z. B.

| Feld | Formel | Verlauf |
|---|---|---|
| `bending` | $\sigma = \lvert 2\zeta - 1 \rvert$ | V-förmig: 1 an beiden Oberflächen, 0 in der Mitte |
| `pulsating` | $\sigma = \zeta$ | linear: 0 innen, 1 außen |

Es gibt **ein Feld für das ganze Projekt** (`config.yaml` → `input.stress_field`); es gilt für alle
Poren und alle Anrisse. Hat Pore_Detection einen Schnitt mit einem anderen Feld ausgewertet
(`stress_field` in `images.json`), wird er trotzdem mit dem Projektfeld gerechnet und im Fenster
orange markiert.
Negative Spannungen (Druck) zählen nicht: $W(\sigma \le 0) = 0$.

## 3. Zonen (innere / äußere Hälfte)

Die Probe ist über die Dicke an $\zeta = 0{,}5$ (`ZONE_BOUNDARY`) in zwei Hälften geteilt. Jede
Pore wird pixelgenau in höchstens zwei Teile zerlegt:

$$
P_i^\mathrm{in} = \{\, p \in P_i : \zeta_p < 0{,}5 \,\}, \qquad
P_i^\mathrm{out} = \{\, p \in P_i : \zeta_p \ge 0{,}5 \,\}
$$

Liegt eine Pore ganz in einer Hälfte, ist der andere Teil leer und fällt weg. Die Teilung wirkt nur
bei `centroid` und `max` (wie in Pore_Detection). `area` braucht sie nicht, `mean` verwendet sie
bewusst nicht.

## 4. Die vier Methoden

### `area`: jedes Pixel mit seiner eigenen Spannung

$$
B_i^\mathrm{area} = \sum_{p \in P_i} W(\sigma_p) \cdot 1\,\mathrm{px}^2
\;\approx\; \int_{\text{Pore } i} W\big(\sigma(\xi,\zeta)\big) \,\mathrm{d}A
$$

Eine Riemann-Summe, also eine diskrete Näherung des Flächenintegrals von $W$ über die Pore. Der
Fehler kommt nur von der Pixelauflösung.

### `centroid`: Spannung am Schwerpunkt, je Hälfte

$$
B_i^\mathrm{centroid} = \sum_{k \in \{\mathrm{in},\,\mathrm{out}\}} A_i^k \cdot W\!\left(\sigma\!\left(\bar\xi_i^{\,k},\ \bar\zeta_i^{\,k}\right)\right),
\qquad
\bar\xi_i^{\,k} = \frac{1}{\lvert P_i^k \rvert}\sum_{p \in P_i^k} \xi_p,\quad
\bar\zeta_i^{\,k} = \frac{1}{\lvert P_i^k \rvert}\sum_{p \in P_i^k} \zeta_p
$$

Gemittelt wird die **Lage**, nicht die Spannung; das Feld wird je Teil nur an einem Punkt
ausgewertet (Mittelpunktregel). Bei einer gekrümmten Pore (C-, L-Form) kann der Schwerpunkt
außerhalb der Pore liegen; die Spannung wird dann an einer Stelle ohne Pore genommen.

### `max`: höchste Spannung, je Hälfte

$$
B_i^\mathrm{max} = \sum_{k \in \{\mathrm{in},\,\mathrm{out}\}} A_i^k \cdot W\!\left(\max_{p \in P_i^k} \sigma_p\right)
$$

Die ganze Teilfläche bekommt die Spitzenspannung. Konservativ: Ein Riss startet an der
höchstbelasteten Stelle. Eine große Pore, die nur mit einem Zipfel in den hoch belasteten Bereich
reicht, wird aber mit ihrer ganzen Fläche hoch bewertet.

### `mean`: Spannung über die ganze Pore gemittelt

$$
B_i^\mathrm{mean} = A_i \cdot W(\bar\sigma_i), \qquad \bar\sigma_i = \frac{1}{\lvert P_i \rvert} \sum_{p \in P_i} \sigma_p
$$

Erst mitteln, dann $W$ bilden, ohne Teilung an der Mitte. Die Spannung wird nur an Stellen der Pore
ausgewertet (kein Problem mit gekrümmten Poren wie bei `centroid`). Nur im q fitter, nicht in
Pore_Detection.

### `run`

Keine eigene Methode: Jeder Schnitt nimmt die Methode aus seiner Zeile in `images.json`
(`pore_stress`), also so, wie Pore_Detection gelaufen ist.

## 5. Vom Beitrag zum Pareto und zum Porenindex

Pro Schnitt $s$ und für die ganze ID (alle Schnitte $s$ der ID, Poren $i$ aller Schnitte):

$$
\Phi^{(s)} = \frac{\sum_{i \in s} B_i}{A_\mathrm{Probe}^{(s)}}, \qquad
\Phi^\mathrm{ID} = \frac{\sum_s \sum_{i \in s} B_i}{\sum_s A_\mathrm{Probe}^{(s)}}, \qquad
\text{Anteil}_i = \frac{B_i}{\sum_{j \in s} B_j} \cdot 100\,\% \quad (i \in s)
$$

- Das Pareto ist eine **Überlagerung der Paretos der Schnitte**: Jeder Schnitt sortiert seine
  Poren nach $B_i$. An Rang $r$ stehen nebeneinander die $r$-te Pore von A, B, C, … (immer in dieser
  Reihenfolge, Farbe = Schnitt); die Balken zeigen $\text{Anteil}_i$ bezogen auf den **eigenen**
  Schnitt, je Schnitt eine Linie mit dem kumulierten Anteil. Die obersten Poren sind die kritischen
  Poren des Schnitts (im Bild mit ihrem Rang nummeriert).
- Unter jedem Bild stehen $\Phi^{(s)}$ und die Anteile der Top 5 / Top N des Schnitts.
- $\Phi$ ist dimensionslos, eine **spannungsgewichtete Porosität** ($W \le 1$ für $\sigma \le 1$).
- Ob ein Balken schraffiert (innere Zone) oder voll (äußere Zone) ist, richtet sich nach dem
  mittleren $\zeta$ der ganzen Pore.
- Das Pareto zeigt **alle** Poren des Schnitts. In den Fit gehen nur Teile mit
  $\sigma_\min \le \sigma \le \sigma_\text{top}$ ein ([FIT.md](FIT.md)).

**Rolle von $n$ und $m$.** Sie steuern, wie stark die Spannung gegenüber der Fläche zählt. Für großes
$m$ ist $W = \sigma^n$: bei $n = 10$ ist $W(0{,}9) \approx 0{,}35$, aber $W(0{,}5) \approx 0{,}001$; kleine
Poren nahe der Oberfläche schlagen dann große Poren in der Mitte. Kleines $m$ lässt $W$ sättigen:
oberhalb von etwa $m$ zählen alle Teile fast gleich.

## 6. Vergleich der Methoden

**Ordnung.** Weil $W$ steigt und kein Pixel mehr als die Spitzenspannung hat, gilt immer

$$
\sum_{p} W(\sigma_p) \;\le\; A \cdot W(\sigma_\mathrm{max}) \qquad\Longrightarrow\qquad \text{area} \;\le\; \text{max}
$$

Zwischen `mean` und `area` entscheidet die Krümmung von $W$ über den Spannungen der Pore
(Jensen-Ungleichung):

- wo $W$ **konvex** ist (unterhalb des Wendepunkts, z. B. immer bei $W = \sigma^n$ mit $n \ge 1$):
  $A \cdot W(\bar\sigma) \le \sum_p W(\sigma_p)$, also `mean` $\le$ `area` – `mean` unterschätzt;
- wo $W$ **konkav** ist (Sättigung, kleines $m$): umgekehrt, `mean` $\ge$ `area`.

`centroid`: Ist $\sigma$ innerhalb einer Hälfte linear, ist die Schwerpunktspannung gleich dem
Mittelwert; `centroid` entspricht dann `mean` je Hälfte.

**Abhängigkeit von der Porenabgrenzung.** Bei `area` ist alles eine reine Summe, daher

$$
\Phi^\mathrm{area} = \frac{1}{A_\mathrm{Probe}} \sum_{p \,\in\, \text{alle Porenpixel}} W(\sigma_p)
$$

$\Phi$ hängt also **nicht** davon ab, wie die Pixel zu Poren gruppiert sind; die Gruppierung bestimmt
nur das Pareto. Bei `centroid`, `max` und `mean` bekommt jede Pore bzw. jeder Teil **einen**
Spannungswert für die ganze Fläche; dort hängt $\Phi$ von der Segmentierung und von der Teilung an der
Mitte ab.

| Methode | Näherung von $\int W(\sigma)\,\mathrm{d}A$ | Zonenteilung | Tendenz | unabhängig von Segmentierung |
|---|---|---|---|---|
| `area` | Summe über Pixel | – (nicht nötig) | genau | ja |
| `centroid` | $A \cdot W(\sigma(\text{Schwerpunkt}))$ | ja | wie `mean` je Hälfte | nein |
| `max` | $A \cdot W(\sigma_\mathrm{max})$ | ja | überschätzt | nein |
| `mean` | $A \cdot W(\bar\sigma)$ | nein | unterschätzt (konvexes $W$) / überschätzt (Sättigung) | nein |

## 7. Prüfung

- Porenteile (Fläche und Spannung je Teil) für `area`, `centroid`, `max`: identisch zu Pore_Detection,
  geprüft über $\sum w\,\sigma^q$ gegen `weighted_area_q…_px2` in `pores.json`
  (`test_data/check_contributions.py`, größte relative Abweichung ~1e-16). $W$ wird aus genau diesen
  Teilen gerechnet.
- $W$ selbst und das Modell: `tests/test_model.py`, `tests/test_pool.py`.
