# Mögliche Fehler, Unstimmigkeiten und logische Probleme

Grundlage: nur der Code (`*.py`, `config.yaml`, `stability.yaml`), keine `.md`-Dateien.
Stand: Branch `v4`, Commit `c5e36ee`. Die Testsuite läuft vollständig durch (109 bestanden). Die Punkte
unten sind daher keine Abstürze im Normalbetrieb, sondern Randfälle, stille Fehlannahmen und
Inkonsistenzen.

Einstufung: **[Hoch]** kann Ergebnisse unbemerkt verfälschen · **[Mittel]** Randfall, Robustheit,
irreführende Anzeige · **[Niedrig]** Kleinigkeit, veralteter Kommentar, toter Code.

---

## 1. Daten einlesen (`q_fitter/data.py`)

### 1.1 [Hoch] Doppelte Riss-Dateien einer ID überschreiben sich still
`data.py:157-168` – `find_cracks` sucht rekursiv (`rglob`) nach `*_cracks.xlsx`. Liegt dieselbe ID
zweimal unterhalb von `cracks_dir` (z. B. eine alte Kopie in einem Unterordner), überschreibt
`result[image_id] = ...` den früheren Eintrag ohne Warnung. Welche Datei gewinnt, hängt nur von der
Sortierung der Pfade ab. Der Fit verwendet dann eventuell die falschen bzw. veralteten Risse.
`geometry.py:113-119` hat dasselbe Muster, setzt `crack_file`/`cracks` neu, **hängt** die Bruchflächen
(`fractures`) aber an. Damit sind Geometrie-Check und Fit für diese ID nicht mehr konsistent.
→ Vorschlag: Bei einer doppelten ID einen Fehler melden oder wenigstens warnen.

### 1.2 [Mittel] Riss-Labels C1, C2, … passen nicht zur `crack_no` des Labelers
`data.py:163-164` und `geometry.py:127-128` – Die Labels werden fortlaufend über die *platzierten*
Risse vergeben (`enumerate(placed.itertuples())`), nicht aus `crack_no` gebildet. Fehlt bei einem Riss in
der Mitte xi/zeta, verschieben sich alle folgenden Nummern. Dasselbe passiert, wenn der Labeler pro
Bruchflächenbild ab 1 zählt. „C3“ im q fitter ist dann nicht der Riss 3 der Excel-Datei.

### 1.3 [Mittel] Poren außerhalb des Probenrahmens bekommen die Randspannung, statt herauszufallen
`data.py:212-213` – `xi, zeta = np.clip(x / length, 0, 1), np.clip(z / thickness, 0, 1)`. Ein
Porenpixel außerhalb des Rahmens (der Rahmen ist kleiner als das ROI, der Rahmen ist leicht schief
o. Ä.) wird an den Rand geschoben. Bei Biegung (`abs(2*zeta-1)`) bekommt er σ = 1, also die
**höchste** Spannung, und zählt im Fit voll mit. Das ist ein Teil der Poren, der im Modell besonders
stark gewichtet wird. Mindestens sollte gezählt bzw. gewarnt werden, wie viele Pixel außerhalb liegen.
Dazu kommt: `pore_xi`/`pore_zeta` (`data.py:222-223`) werden aus den geklemmten Werten gemittelt,
`pore_xy` (`data.py:226-227`) aus den ungeklemmten. Lage im Bild und Zonenfarbe können sich daher
widersprechen.

### 1.4 [Mittel] Originalbild wird ohne Größenprüfung gegen `labels.tif` verwendet
`data.py:258-264` – Wird `draw_path`/`path` gefunden, wird das Bild mit den Rahmenkoordinaten aus
`images.json` gerade gerichtet, ohne `original.shape[:2] == labels.shape` zu prüfen. Ist das Original
skaliert, beschnitten oder ein anderes Bild (z. B. eine verkleinerte Darstellung als `draw_path`), passen
Bild, Porennummern und Riss-Markierungen nicht mehr zusammen. Für die Maske gibt es diese Prüfung
(`data.py:266`), für das Original nicht.

### 1.5 [Mittel] Fehlende `images.json` in einem `<ID>_results`-Ordner beendet das ganze Programm
`data.py:173` – `read_rows(folder / "images.json")` steht außerhalb des `try` in `load_sample`. Ein
einzelner unvollständiger Ordner wirft `FileNotFoundError`, und `main.py` beendet sich. Das
widerspricht dem Prinzip in `data.py:176` („one bad image must not stop the program“). Dasselbe gilt in
`geometry.py:106`.

### 1.6 [Niedrig] Fehlende Spalten in der Riss-Excel ergeben einen Traceback statt einer Meldung
`data.py:144-148` – `table["crack_no"]`, `table["image"]`, `table["xi"]` usw. werfen `KeyError`.
`main.py:28`, `geometry_main.py:29` und `stability_main.py:110` fangen nur `ValueError` und
`FileNotFoundError` ab. Ebenso: `KeyError` bei fehlendem `formula` in `fit.curves` (`curves.py:47`) und
`AttributeError`, wenn ein Eintrag von `fit.curves` kein Dict ist (`curves.py:46`).

### 1.7 [Niedrig] Zonenzuordnung mit geklemmtem zeta
`data.py:240` – Die Zone wird über `zeta >= ZONE_BOUNDARY` mit dem geklemmten zeta bestimmt, der
Schwerpunkt pro Teil (`data.py:245-246`) ebenfalls aus geklemmten Koordinaten. Ob Pore_Detection
vor oder nach dem Klemmen mittelt, lässt sich aus dem Code nicht prüfen. `check_contributions.py`
würde einen Unterschied aufdecken, prüft aber nur die Methode des Laufs.

---

## 2. Pool / Modellkurve (`q_fitter/pool.py`)

### 2.1 [Mittel] Pareto im Fenster und Fit-Modell betrachten unterschiedliche Porenmengen
`data.py:82-85` (`Image.contributions`), genutzt in `plot.py:215`: Der Pareto und Φ enthalten **alle**
Poren, auch solche mit σ < `sigma_min` oder σ > `sigma_top`. Der Fit (`pool.py:109`) nimmt nur Teile mit
σ in [sigma_min, sigma_top]. Die im Fenster als „kritisch“ angezeigten Poren sind also nicht genau die,
die das gefittete n, m bestimmen. Das ist vielleicht so gewollt, steht aber nirgends im Plot.

### 2.2 [Niedrig] `pore_contributions` nutzt exakte Teile, das Modell gebinnte Teile
`pool.py:261-263` rechnet W(σ) pro Teil exakt, `pool.curves` rechnet W am gewichteten Mittel-σ je
Bin. Laut Docstring ist der Unterschied < 1e-5. Für die Reihenfolge der Kandidaten in der
Einflussanalyse spielt das keine Rolle, es ist aber eine zweite, leicht abweichende Rechnung desselben
Modells.

### 2.3 [Niedrig] Zonen-Schraffur nach Schwerpunkt, Beitrag nach Teilen
`plot.py:257` – „inner zone“ wird nach `pore_zeta` (Schwerpunkt der ganzen Pore) schraffiert. Mit
centroid/max wird die Pore aber an der Zonengrenze geteilt. Eine Pore, die über die Grenze reicht,
wird ganz einer Zone zugeordnet.

---

## 3. Fit (`q_fitter/fit.py`)

### 3.1 [Hoch] Ein besseres Minimum am Bereichsrand wird als „undetermined“ gemeldet
`fit.py:243` – `if np.nanmin(function(ends)) - value < UNDETERMINED_RMS`. Ist das RMS am Bereichsende
**kleiner** als am gefundenen Optimum (die Differenz ist negativ), hat die Verfeinerung ein lokales
Minimum geliefert, und der Fit ist falsch. Der Code meldet das aber nur als „nicht durch die Daten
bestimmt“. Der Fall sollte getrennt behandelt werden: das Ende als neues Optimum übernehmen oder
deutlich warnen.

### 3.2 [Mittel] Prüfung auf „undetermined“ nur an den beiden Enden, jeweils ein Parameter allein
`fit.py:231-245` – Geprüft wird nur, ob man einen Parameter bei festem anderem bis ans Bereichsende
schieben kann. Ein langes, schräges Tal in (n, m), das nicht bis an eine Bereichskante reicht oder nur
schräg dorthin führt, wird nicht erkannt. Solche Täler sind laut Docstring in `fit.py:21-22` aber der
typische Fall. Das Kennzeichen sagt also weniger aus, als der Name verspricht.

### 3.3 [Mittel] `nanargmin` bricht ab, wenn ein Scan nur NaN liefert
`fit.py:178` – `np.nanargmin(values, axis=1)` wirft `ValueError` („All-NaN slice“), sobald eine Kurve
an allen Scanpunkten NaN ergibt. Im Fenster passiert das im Qt-Slot (`window.py:330`), in der
Stabilitätsanalyse bricht der ganze Lauf ab, statt nur diesen Draw als NaN zu werten.

### 3.4 [Niedrig] Bei mehreren Formelkurven wird jede Kurve mit allen Kurven gerechnet
`fit.py:189` – `lambda u: rms(u)[k]`: `rms` berechnet bei jedem Aufruf das Modell **und** die
Abstände zu allen Kurven, verwendet wird nur Kurve k. Das ist korrekt, kostet bei K Kurven aber
unnötig. Das Modell selbst wird ohnehin für jeden Punkt neu berechnet.

### 3.5 [Niedrig] Methode „run“ und die gleiche explizite Methode werden doppelt gefittet
`fit.py:123-133` – Der Cache ist nach dem Methodennamen geschlüsselt. Sind alle Schnitte mit
`centroid` gelaufen, sind „run“ und „centroid“ dieselben Daten, Pool und Fit werden aber zweimal
berechnet. In gemischten Projekten ist das korrekt, sonst nur doppelte Rechenzeit.

### 3.6 [Niedrig] Veraltete Docstrings
- `fit.py:13-14`: „highest stress of the fields of the sections“. Es gibt inzwischen nur noch **ein**
  Projektfeld (`data.py:110-111`). `field_max` (`fit.py:248-261`) bildet trotzdem das Minimum über
  „mehrere“ Felder.
- `stress.py:2`: „so that g is computed“, ein Überbleibsel aus dem g^q-Modell.
- `stress.py:81-85` `usable_keys` („selection in the launcher“) wird nirgends verwendet (toter Code).
- `test_data/check_contributions.py:2` spricht von `A·g^q`. Als Prüfung der Teile ist das weiter
  gültig, den Bezug zum aktuellen Modell sollte man aber klarstellen.

---

## 4. Kurven / Formeln (`q_fitter/curves.py`)

### 4.1 [Mittel] Dezimalkomma-Ersetzung verändert Funktionsargumente ohne Leerzeichen
`curves.py:34` – `re.sub(r"(?<=\d),(?=\d)", ".", s)` macht aus `max(1,2)` → `max(1.2)`, aus
`clip(x,0,1)` → `clip(x,0.1)` und aus `where(x>0,1,0)` → `where(x>0.1,0)`. Laut Docstring gilt das als Konvention („separate function
arguments with ', '“). Fehlt das Leerzeichen, gibt es oft einen Fehler (`max`, `where`).
`clip(x,0.1)` ist in neueren NumPy-Versionen aber gültig (nur Untergrenze), und dann entsteht still
eine falsche Kurve.

### 4.2 [Niedrig] Formelkurven werden nicht auf Werte außerhalb von [0, 1] geprüft
`curves.py:61-62` – Gewarnt wird nur, wenn die Kurve fällt. Eine Kurve, die zwischendurch über 100 %
oder unter 0 % geht (z. B. eine kubische Trendlinie mit Überschwinger), wird ohne Hinweis gefittet.

---

## 5. Stabilitätsanalyse (`q_fitter/stability.py`, `stability_main.py`)

### 5.1 [Mittel] Fehlgeschlagene Fits verzerren `at_limit_%` / `undetermined_%`
`stability.py:183-187` – `_share` mittelt über **alle** Zeilen einer Kurve, auch über Draws ohne Fit
(n = NaN, `at_limit` = ""). Diese zählen als „nicht am Rand“. `fits` in der Summary zählt dagegen nur
gültige Werte. Die Prozentangaben beziehen sich damit auf eine andere Grundmenge als die Statistik
daneben.

### 5.2 [Mittel] `unit: image` – Risse zählen voll, auch wenn nur ein Teil der Schnitte gezogen ist
`stability.py:90-97` – Die Risse einer ID zählen einmal, sobald **ein** Schnitt gezogen ist, und
ebenfalls nur einmal, wenn alle Schnitte mehrfach gezogen wurden. Beim Bootstrap nach Schnitten
schwankt so nur die Porenseite, die Rissseite praktisch nicht. Die Streuung von n, m wird damit
tendenziell **unterschätzt**. Im Docstring ist das beschrieben, im Ergebnis-Excel aber nicht erkennbar.

### 5.3 [Niedrig] Dieselbe Prüfung „Fit mit allen Daten möglich?“ dreimal
In `stability_main.py:39-42` wird `full.ok` geprüft, `run()` (`stability.py:128-130`) und `influence()`
(`stability.py:196-198`) fitten aber jeweils erneut und prüfen erneut. Durch den Cache ist das
harmlos, die Prüfung ist nur dreifach vorhanden.

---

## 6. Fenster und Plots (`q_fitter/window.py`, `plot.py`, `fitplot.py`)

### 6.1 [Mittel] Wartecursor bleibt hängen, wenn beim Speichern etwas anderes als `OSError` auftritt
`window.py:292-303` – `setOverrideCursor` / `restoreOverrideCursor` stehen nicht in `try/finally`.
Wirft `savefig` z. B. einen `ValueError` (Matplotlib), bleibt der Wartecursor dauerhaft aktiv.

### 6.2 [Niedrig] RMS-Karte mit `shading="nearest"` auf logarithmischer Achse
`fitplot.py:107` – `pcolormesh(..., shading="nearest")` legt die Zellgrenzen linear in die Mitte
zwischen den Scanpunkten. Für einen Log-Parameter (m, `log: true`) sind die Zellen auf der Log-Achse
daher sichtbar ungleich und gegenüber den Scanpunkten verschoben. Konturen und Marker stimmen, nur die
Farbflächen sind versetzt.

### 6.3 [Niedrig] Variable `n` wird in `set_parameters` überschrieben
`plot.py:249` – `n = len(self.images)` verdeckt den Parameter n (Weibull-Form). Aktuell wird n danach
nicht mehr als Parameter gebraucht, beim Erweitern der Funktion ist das aber eine Falle.

### 6.4 [Niedrig] `set_value` löst `changed()` doppelt aus
`window.py:137-139` – `spin.setValue` feuert `valueChanged` → `_spin_changed`, danach wird
`_spin_changed` noch einmal explizit aufgerufen. Durch den Timer harmlos, aber unnötig.

### 6.5 [Niedrig] Schleifenvariable `_` wird verwendet
`plot.py:197-205` – `for _ in range(3): ... if _ == 0:` funktioniert, `_` signalisiert aber eigentlich
„nicht verwendet“.

---

## 7. Geometrie-Check (`q_fitter/geometry.py`, `geometry_view.py`)

### 7.1 [Mittel] „Alle IDs“-Vergleich vermischt ID-Unterschiede mit dem Messfehler
`geometry_view.py:98-123`, aufgerufen aus `draw_all` (`geometry_view.py:182`): Verglichen wird der
Median aller Bruchflächen-Rahmen mit dem Median aller Schnitt-Rahmen **über alle IDs**. Haben die IDs
unterschiedliche Größen und unterschiedlich viele Bruchflächen bzw. Schnitte, zeigt der Balken die
Zusammensetzung der Stichprobe und nicht den systematischen Fehler zwischen Labeler und Pore_Detection.
Richtig wäre, die Differenzen pro ID zu bilden und dann zu mitteln. Zusätzlich passt der Docstring
von `draw_all` (`geometry_view.py:164-165`: „error … of every frame against the median of all frames“)
nicht zur Implementierung.

### 7.2 [Mittel] `in_scale` gegen den globalen Median wirft echte Größenunterschiede raus
`geometry_view.py:167-177` – In `draw_all` gilt jeder Rahmen, der mehr als Faktor 3 vom Median
**aller** IDs abweicht, als „falsche Skala“ und wird nicht gezeichnet. Bei Proben unterschiedlicher
Größe im selben Projekt fallen echte Rahmen weg.

### 7.3 [Mittel] Riss einer fremden Bruchfläche zugeordnet, wenn der Bildname nicht passt
`geometry.py:227` und `geometry_view.py:142` – `fractures.get(crack.image) or geometry.fractures[0]`:
Wird der Bildname nicht gefunden (Tippfehler, umbenanntes Bild), wird still die erste Bruchfläche
verwendet. Die µm-Differenzen in der Tabelle sind dann falsch, ohne dass es auffällt.

### 7.4 [Niedrig] Division durch null bei Dicke 0
`geometry.py:66-67` – `aspect = length_px / thickness_px` sind Python-Floats. Ein Rahmen mit Dicke
0 löst `ZeroDivisionError` aus und bricht `frame_table` ab (keine NumPy-Division mit inf).

### 7.5 [Niedrig] Keine Outline und kein Hinweis, wenn `frame_origin_px` fehlt, die Maske aber existiert
`geometry.py:167-170` – Ist der Ursprung keine Liste, die Maske aber vorhanden, bleibt `outline = None`
und `note` leer. Der Grund fehlt in der Anzeige.

### 7.6 [Niedrig] Unbenutzter Parameter `tolerance`
`geometry_view.py:126`, `163` – `draw_id`/`draw_all` bekommen `tolerance`, verwenden ihn aber nicht.

### 7.7 [Niedrig] Speichern der PNGs ohne Fehlerbehandlung
`geometry_view.py:281-282` – Bei der Excel-Datei wird `PermissionError` abgefangen, bei den PNGs
nicht. Eine gesperrte PNG lässt den Slot mit einer Exception abbrechen.

---

## 8. Konfiguration (`q_fitter/config.py`, `config.yaml`)

### 8.1 [Niedrig] Einige Plot-Einstellungen werden nicht beim Start geprüft
`config.py:83-101` – Der Docstring verspricht, dass alles beim Einlesen geprüft wird. `plot.top`,
`plot.numbered`, `plot.red_top`, `plot.picture_margin`, `output.dpi` und `fit.panel_height_px` werden aber
nicht auf sinnvolle Werte geprüft. `plot.picture_scale` (`data.py:282-283`) und `plot.picture_labels`
(`plot.py:67-68`) werden erst später geprüft, im Fall von `picture_scale` in einem Thread pro Bild. Der
Fehler landet dann als `note` bei jedem Bild statt als klare Startmeldung.

### 8.2 [Niedrig] `bool(entry["log"])` akzeptiert jede Zeichenkette als `true`
`config.py:120` – Ein YAML-Wert `"false"` in Anführungszeichen wäre ein String und damit `True`.

### 8.3 [Niedrig] `requirements.txt` ohne Versionen
Der Code nutzt `X | None` (Python ≥ 3.10), `minimize(..., method="Nelder-Mead", bounds=...)`
(SciPy ≥ 1.7) und `layout="constrained"`/`loc="outside ..."` (Matplotlib ≥ 3.7). Ohne Mindestversionen
kann eine ältere Umgebung erst zur Laufzeit scheitern.

---

## Kurzüberblick nach Priorität

| Prio | Punkt | Ort |
|---|---|---|
| Hoch | Doppelte Riss-Dateien überschreiben sich still | `data.py:157-168`, `geometry.py:113-119` |
| Hoch | Besseres Minimum am Rand wird nur als „undetermined“ gemeldet | `fit.py:243` |
| Mittel | Poren außerhalb des Rahmens bekommen Randspannung (bei Biegung σ = 1) | `data.py:212-213` |
| Mittel | Originalbild ohne Größenprüfung gegen labels.tif | `data.py:258-264` |
| Mittel | Fehlende images.json beendet das ganze Programm | `data.py:173` |
| Mittel | Riss-Labels ≠ crack_no | `data.py:163-164` |
| Mittel | Pareto zeigt andere Porenmenge als der Fit | `plot.py:215` vs. `pool.py:109` |
| Mittel | undetermined-Test erkennt schräge Täler nicht | `fit.py:231-245` |
| Mittel | All-NaN-Scan → Absturz | `fit.py:178` |
| Mittel | Dezimalkomma-Regex verändert Funktionsargumente | `curves.py:34` |
| Mittel | at_limit_%/undetermined_% mit falscher Grundmenge | `stability.py:183-187` |
| Mittel | unit image: Rissseite schwankt kaum → Streuung unterschätzt | `stability.py:90-97` |
| Mittel | Wartecursor hängt bei Nicht-OSError | `window.py:292-303` |
| Mittel | Geometrie „alle IDs“ vermischt ID-Mix und Fehler | `geometry_view.py:98-123` |
| Mittel | Globaler Median wirft echte Rahmen raus | `geometry_view.py:167-177` |
| Mittel | Riss still der ersten Bruchfläche zugeordnet | `geometry.py:227` |
