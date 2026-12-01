# Annahmen und Einschränkungen

Was der q fitter stillschweigend annimmt, was daraus folgt und wie man es prüfen kann. Gegliedert
nach den Schritten der Auswertung. Die Mathematik selbst steht in [FIT.md](FIT.md) und
[PORENSPANNUNG.md](PORENSPANNUNG.md).

Kurzfassung: Der q fitter vergleicht nur die **Form** der Verteilung der Anrisse über die relative
Spannung mit der Form der Verteilung von $\sum A \cdot W(\sigma)$ der Poren in den Schliffen. Alles,
was diesen Vergleich zulässig macht, ist eine Annahme: dass Anrisse an Poren entstehen, dass die
Schliffe die Proben vertreten, dass das Spannungsfeld stimmt und dass die Proben vergleichbar sind.

---

## 1. Physikalisches Modell: Anriss ∝ A · W(σ)

| Annahme | Folge / Einschränkung | Prüfen |
|---|---|---|
| **Jeder Anriss entsteht an einer Pore.** Andere Ursachen (Oberflächenrauheit, Einschlüsse, Gefügefehler, Bearbeitungsspuren) kommen im Modell nicht vor. | Risse aus anderen Ursachen verfälschen die Zielkurve; der Fit schreibt sie den Poren zu. | Bruchflächen ansehen; nicht porenbedingte Anrisse aus der Rissdatei nehmen. |
| **Der Beitrag einer Pore ist proportional zu ihrer Fläche A.** Form, Orientierung, Kerbschärfe, Rundheit zählen nicht. | Eine lange, scharfe Pore zählt wie eine runde gleicher Fläche. Ist die Kerbwirkung wichtig, beschreibt A·W(σ) die Gefährlichkeit nur grob. | Liegen die Anrisse bevorzugt an Poren mit bestimmter Form, ist die Annahme verletzt. |
| **Poren wirken unabhängig voneinander.** Keine Wechselwirkung von Poren in Clustern, kein Einfluss des Abstands zwischen Poren. | Porennester werden als Summe einzelner Poren bewertet. | Einflussanalyse: Bestimmen wenige benachbarte Poren das Ergebnis? |
| **Nur die Nennspannung σ des Feldes am Ort der Pore zählt** (keine örtliche Spannungserhöhung durch die Pore selbst, keine Eigenspannungen, kein Spannungsgradient über die Pore außer bei `area`). | Eigenspannungen aus Fertigung oder Wärmebehandlung fehlen. Nahe der Oberfläche kann das das Ergebnis stark verschieben. | Bei bekannten Eigenspannungen ein Feld verwenden, das sie enthält. |
| **W ist eine zweiparametrige Weibull-Funktion**, skaliert auf W(1) = 1. | Andere Formen der Spannungsabhängigkeit (z. B. mit Schwelle, mit Plateau unterhalb einer Grenze) werden nur näherungsweise getroffen. W(1) = 1 heißt: nur **relative** Gewichte, keine absolute Anrisswahrscheinlichkeit. | RMS und Verlauf der Modellkurve gegen die Zielkurve im Panel. Ein systematischer Bogen (Modell erst darüber, dann darunter) deutet auf eine unpassende Form. |
| **Nur die Form der Verteilung zählt**, nicht die Zahl der Anrisse und nicht die Lebensdauer. | Aussagen über Lebensdauer oder Anrisszahl sind mit n, m allein nicht möglich. | – |
| **Unterhalb von σ_min (0,5) wird nichts modelliert.** Poren und Anrisse dort werden weggelassen. Verglichen wird die bedingte Verteilung in [σ_min, σ_top]. | Anrisse bei kleiner Spannung (z. B. an großen Poren nahe der neutralen Faser) bleiben unberücksichtigt, ebenso wie die Poren dort. Das Panel nennt die Zahl der weggelassenen Anrisse. | Viele Anrisse unter σ_min heißt: der Bereich passt nicht oder es gibt andere Ursachen. |

## 2. Schliffe stehen für die Probe (2D statt 3D)

| Annahme | Folge / Einschränkung | Prüfen |
|---|---|---|
| **Die Poren im Schliff sind repräsentativ für die Poren im hoch belasteten Volumen.** Der Anteil der Porenfläche in einer Spannungsklasse entspricht dem Anteil im Volumen (Stereologie: Flächenanteil ≈ Volumenanteil, gilt im Mittel bei zufälliger Lage des Schliffs). | Ein Schliff zeigt nur eine Ebene. Die Pore, an der der Riss tatsächlich startete, liegt fast nie im Schliff. Wenige oder kleine Schliffe streuen stark. | Mehrere Schliffe je Probe; Stabilitätsanalyse mit `unit: image`. |
| **Die Größenverteilung im Schliff entspricht der im Volumen.** Schnittflächen von Poren sind im Mittel kleiner als ihr größter Querschnitt; große Poren werden häufiger geschnitten. | A ist die Schnittfläche, nicht die wahre Porengröße. Die Gewichtung großer Poren kann systematisch verzerrt sein; das geht in n, m ein. | – (nur mit 3D-Daten, z. B. CT, zu prüfen) |
| **Der Schliff liegt im selben Spannungsbereich wie die Bruchfläche** (Lage entlang der Probe, ξ). | Liegt der Schliff an einer anders belasteten Stelle (z. B. außerhalb der Messlänge), stimmen die Porenspannungen nicht. | Geometrieprüfung (`geometry_main.py`, [GEOMETRIE.md](GEOMETRIE.md)). |
| **Die Porenerkennung ist vollständig und richtig** (labels.tif). | Übersehene kleine Poren oder als Pore erkannte Kratzer/Ausbrüche verschieben die Porenkurve. | Stichproben der Masken; Pareto im Fenster (größte Poren plausibel?). |

## 3. Spannungsfeld und Koordinaten

| Annahme | Folge / Einschränkung | Prüfen |
|---|---|---|
| **Ein Spannungsfeld für das ganze Projekt** (`input.stress_field`), für alle Poren und alle Anrisse. Alle Proben haben dieselbe Geometrie und dieselbe Belastungsart. | Proben mit anderer Belastung (Zug-Druck statt Biegung) dürfen nicht im selben Projekt sein. Ein Schliff, den Pore_Detection mit einem anderen Feld ausgewertet hat, wird trotzdem mit dem Projektfeld gerechnet (orange Warnung). | Warnungen beim Laden. |
| **Das Feld ist relativ** (1 = höchste Spannung der Probe) und bei allen Proben gleich normiert. | Unterschiedliche Lastniveaus der Proben sind unsichtbar: Eine Probe mit höherer Last hat dasselbe σ = 1. Die Verteilung der Anrisse über σ_rel wird so behandelt, als hinge sie nicht vom Lastniveau ab. | Proben gleichen Lastniveaus zusammen auswerten oder das Lastniveau getrennt betrachten. |
| **Relative Koordinaten (ξ, ζ) bedeuten in Schliff und Bruchfläche dasselbe.** Ein Anriss bei ζ = 0,9 auf der Bruchfläche wird mit Poren bei ζ = 0,9 im Schliff verglichen. | Weichen Dicke oder Rahmen von Schliff und Bruchfläche ab, liegt σ am Riss falsch. Bei steilem Gradienten (Biegung nahe der Oberfläche) wirkt sich das stark aus. | Geometrieprüfung: Spalte `d_below_outer_um`. |
| **Der Probenrahmen ist richtig erkannt** (Ursprung, Winkel, Länge, Dicke). | Ein falscher Rahmen verschiebt alle σ eines Schliffs. | Bild im Fenster (gerader Streifen, Oberfläche oben); Geometrieprüfung. |
| **Die höchste Spannung des Feldes (σ_top) wird auf einem Raster von 401 × 401 Punkten gefunden.** | Bei einer Formel mit spitzem Maximum zwischen den Rasterpunkten ist σ_top leicht zu klein; Poren knapp darunter fehlen dann. | Bei FEM-Gittern liegt das Maximum auf einem Knoten und wird genau getroffen. |

## 4. Anrissdaten

| Annahme | Folge / Einschränkung | Prüfen |
|---|---|---|
| **Der Anrissort ist richtig bestimmt** (Labeler, ξ und ζ im Rahmen der Bruchfläche). | Ein falsch gesetzter Ursprung verschiebt σ des Risses. | Bruchflächen im Labeler prüfen. |
| **Mehrere Anrisse einer Probe sind unabhängige Ereignisse.** | Folgerisse oder Anrisse, die sich gegenseitig auslösen, zählen trotzdem einzeln. Viele Anrisse einer Probe prägen die Zielkurve stark. | Einflussanalyse: Bestimmt eine ID mit vielen Rissen das Ergebnis? |
| **Proben ohne Anriss (Durchläufer) tragen nichts zur Zielkurve bei.** Es gibt keine Zensierung im Modell. | Die Zielkurve beschreibt nur Proben, die gerissen sind. | – |
| **Risse ohne Lage** (kein Rahmen im Labeler) und **Risse außerhalb [σ_min, σ_top]** werden weggelassen. | Die Zielkurve ist bedingt auf den Bereich; viele weggelassene Risse machen sie unsicher. | Zahl im Fit-Panel und im Fenster. |
| **Anrisse von IDs ohne Porenergebnisse** werden verwendet, mit σ aus dem Projektfeld. | Ihre Poren kennt das Modell nicht (siehe Gewichtung). | Kopfzeile „no pore results“ im Fenster. |

## 5. Gewichtung der Proben (`fit.weight`)

### `none`: alles in einen Topf

| Annahme | Folge / Einschränkung |
|---|---|
| **Alle Proben stammen aus derselben Grundgesamtheit**: gleiche Verteilung der Porenfläche über σ. Woher eine Pore oder ein Riss kommt, ist egal. | Unterscheiden sich die Proben systematisch (Charge, Prozess, Lage im Bauteil), vergleicht der Fit Risse der einen Probe mit Poren der anderen. |
| Eine ID zählt im Modell mit ihrer **Porenmenge**: mehr Schliffe, größere Schliffe oder mehr Poren = mehr Gewicht. | Eine Probe mit vielen Schliffen, aber wenigen Rissen, prägt die Porenkurve stärker als die Rissdaten rechtfertigen. |
| IDs **ohne Risse** zählen im Modell voll mit. | Richtig, solange sie aus derselben Grundgesamtheit stammen. |

### `cracks`: jede Probe mit der Zahl ihrer Anrisse

| Annahme | Folge / Einschränkung |
|---|---|
| **Die Anrisse einer Probe entstehen an den Poren dieser Probe**; jede Probe hat ihre eigene Porenverteilung, und ihre Schliffe sind repräsentativ für sie. | Bei wenigen oder kleinen Schliffen je Probe ist die Porenkurve einer einzelnen Probe sehr unsicher – unsicherer als die Kurve aller Poren zusammen. |
| Gewicht einer ID = Zahl ihrer Anrisse in [σ_min, σ_top]; die Zahl der Schliffe zählt nicht. | Eine ID mit vielen Anrissen und nur einem kleinen Schliff bestimmt das Modell mit einer unsicheren Kurve stark. |
| IDs **ohne Anrisse** zählen nicht. | Ihre Poren gehen nur in die gemeinsame Ersatzkurve ein (nächste Zeile). |
| IDs **mit Anrissen, aber ohne Poren im Bereich** bekommen die Kurve aller Poren zusammen. | Für diese Proben gilt wieder die Annahme von `none` (gleiche Grundgesamtheit). |
| Mit `target: formula` werden die Anrisse aus `input/cracks` als Gewichte genommen. | Stammt die Formelkurve von anderen Proben, passen die Gewichte nicht zur Kurve. |

**Wann welche:** `none`, wenn die Proben aus einer Charge stammen und vergleichbar sind; `cracks`,
wenn sich die Proben unterscheiden können und je Probe genug Schliffe vorliegen. Weichen die
Ergebnisse beider deutlich voneinander ab, sind die Proben nicht vergleichbar.

## 6. Porenspannung (`stress.pore_stress`)

| Methode | Annahme | Einschränkung |
|---|---|---|
| `area` | Jedes Pixel einer Pore trägt mit seiner eigenen Spannung bei (Integral von W über die Porenfläche). | Am genauesten im Sinne des Modells; unabhängig davon, wie Pixel zu Poren gruppiert sind. |
| `centroid` | Die Spannung am Schwerpunkt (je Hälfte) steht für die ganze Teilfläche. | Bei gekrümmten Poren kann der Schwerpunkt außerhalb liegen. Unterschätzt bei konvexem W. |
| `max` | Die höchste Spannung (je Hälfte) gilt für die ganze Teilfläche: der Anriss startet am höchst belasteten Punkt. | Überschätzt immer; große Poren, die nur mit einem Zipfel in den hoch belasteten Bereich reichen, zählen voll. Liefert systematisch andere n, m als `area`. |
| `mean` | Die über die Pore gemittelte Spannung gilt für die ganze Pore. | Unterschätzt bei konvexem W, überschätzt bei Sättigung. |
| alle | **Teilung an ζ = 0,5** bei `centroid` und `max` (wie Pore_Detection). | Für Biegung sinnvoll (beide Hälften belastet). Für andere Felder ist die Teilung willkürlich. |

Die Methoden sind verschiedene Modelle: n und m sind nur innerhalb einer Methode vergleichbar.

## 7. Fit

| Annahme | Folge / Einschränkung | Prüfen |
|---|---|---|
| **Kleinste Quadrate auf der kumulierten Kurve** (RMS auf `fit.points` gleichmäßig verteilten Spannungen). Alle Gitterpunkte zählen gleich. | Kein Maximum-Likelihood-Schätzer. Die Punkte einer kumulierten Treppe sind stark korreliert; der RMS ist kein statistisches Gütemaß und gibt keine Unsicherheit an. Ob der Schätzer bei endlicher Rissanzahl systematisch verzerrt ist, ist nicht geklärt: in einem ersten Test mit 8 synthetischen Datensätzen (je 603 Risse, wahr n = 8) lag n im Mittel bei 7,5 ± 0,6 – das kann Zufall oder eine kleine Verzerrung sein. | Unsicherheit über die Stabilitätsanalyse (Bootstrap); Verzerrung mit mehr synthetischen Datensätzen klären. |
| **n und m sind aus der Form bestimmbar.** Das gilt nur, wenn der Übergang der Weibull-Kurve (σ ≈ m) im Vergleichsbereich liegt. | Für m ≫ 1 ist W = σ^n, m ist dann bedeutungslos (Meldung „not determined“). Im Übergangsbereich bilden n und m ein schräges Tal: viele Paare passen fast gleich gut. | RMS-Karte im Panel; Punktwolke n gegen m der Stabilitätsanalyse. |
| **„not determined“** wird festgestellt, indem ein Parameter bis ans Ende seines Bereichs geschoben wird, der andere **festgehalten** (kein Profil, bei dem der andere nachgeführt würde), Schwelle 0,01 %-Punkte RMS. | Ein Parameter, der sich nur zusammen mit dem anderen verschieben lässt (schräges Tal), wird nicht als unbestimmt gemeldet. | RMS-Karte: lange Täler. |
| **Das globale Minimum liegt in der Nähe des besten Rasterpunkts** (Raster mit `fit.scan` Punkten je Parameter, danach Nelder-Mead). | Ein schmales zweites Minimum zwischen den Rasterpunkten kann übersehen werden. | `fit.scan` erhöhen; RMS-Karte. |
| **Die Bereiche von n und m enthalten das Optimum.** | Liegt es am Rand, wird „at the edge of its range“ gemeldet; der Wert ist dann nur eine Grenze. | Meldung im Panel; Bereich vergrößern. |
| **Eine Formelkurve (Trendlinie) gibt die Anrisse wieder.** | Eine kubische Trendlinie glättet; ihre Form an den Enden ist oft Artefakt. Sie wird auf 0 bei σ_min und 1 bei σ_top skaliert. | Mit `target: cracks` vergleichen (graue Treppe im Panel). |
| **Klassen statt einzelner Teile** (32 Klassen je Gitterintervall, W am gewichteten Mittel der Klasse). | Abweichung vom exakten Ergebnis < 10⁻⁶ (getestet); praktisch ohne Folge. | `tests/test_pool.py`. |

## 8. Stabilitätsanalyse

| Annahme | Folge / Einschränkung |
|---|---|
| **Bootstrap:** Die Einheiten (IDs bzw. Schliffe) sind unabhängig und gleich verteilt, und es gibt genug davon. | Bei wenigen IDs (unter etwa 10) gibt es nur wenige verschiedene Ziehungen; das Intervall ist dann wenig aussagekräftig (Hinweis in der Ausgabe). |
| **`unit: image`** behandelt Schliffe als unabhängig. | Schliffe einer Probe sind korreliert; die Streuung wird unterschätzt. Für ein Konfidenzintervall `id` oder `hierarchical` verwenden. |
| **Perzentil-Intervall** der Läufe. | Einfache Form ohne Korrektur von Verzerrung; bei schiefen Verteilungen (typisch für m) nur grob. |
| **`exclude`** zeigt, wie stark das Ergebnis von den Proben abhängt. | Das ist kein Konfidenzintervall. |
| Alle Läufe nutzen **denselben σ-Bereich** (σ_top aus allen Daten) und dieselben Bereiche von n, m. | – |

## 9. Einflussanalyse

| Annahme | Folge / Einschränkung |
|---|---|
| **Einfluss = Änderung von n, m beim Weglassen** (Leave-one-out) einer ID bzw. Pore. | Zeigt den Einfluss einzeln; zwei ähnliche Poren können sich gegenseitig vertreten und erscheinen dann beide als unwichtig. |
| **Nur die größten Poren** (`influence.pores`, nach ihrem Anteil am Modell) werden getestet. | Eine kleine Pore mit großem Einfluss (z. B. am Rand des σ-Bereichs) kann fehlen. |
| **Weglassen einer Pore ändert das Ergebnis nur wenig**: der Fit startet beim Ergebnis aller Daten und sucht nur in der Nähe. | Springt das Optimum durch eine einzelne Pore in ein anderes Tal, wird das nicht gefunden. |
| Die **kumulierte Linie** der Paretos addiert die einzelnen Änderungen. | Änderungen sind nicht additiv; die Linie dient nur der Orientierung. |

## 10. Was die Annahmen insgesamt bedeuten

- n und m beschreiben, **wie die Anrisse sich über die Spannung relativ zur Porenfläche verteilen** –
  für genau diese Proben, dieses Spannungsfeld und diese Porenspannungs-Methode.
- Übertragbar auf andere Bauteile sind sie nur, wenn dort dieselben Annahmen gelten (gleicher
  Werkstoff und Prozess, ähnliche Porenformen, Anrisse an Poren).
- Mit wenigen Anrissen (Dutzende) ist meist nur n belastbar; m braucht viele Anrisse und einen
  Übergang der Weibull-Kurve im Vergleichsbereich.
- Die wichtigsten Kontrollen im Programm: RMS-Karte und Meldungen im Fit-Panel, Stabilitätsanalyse
  (Streuung, n gegen m), Einflussanalyse (einzelne IDs oder Poren dominant?), Vergleich von
  `weight: none` und `cracks`, Geometrieprüfung.
