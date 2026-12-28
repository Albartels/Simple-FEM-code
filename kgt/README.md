# KGT-Modell mit Hertz-Federn

FE-Modell des Kugelgewindetriebs (17-mm-Variante) für den Simple-FEM-code: Spindel und Kolben aus `C3D8`,
je Kugel zwei gekreuzte Federn (`T3D2` + `*HERTZ`), Anbindung über verteilte Kopplungen (RBE3).

Stand: Der Kolben ist noch ein **glattes Rohr ohne Verzahnung**. Entwurfsrechnung, kein Festigkeitsnachweis.

```
python kgt/kgt_modell.py --lastfall axial --rechnen     # .inp schreiben, mit FEM.py rechnen, auswerten
python kgt/kgt_modell.py --lastfall zahn --rechnen
python kgt/kgt_kontrolle.py --lastfall zahn --netz mittel  # unabhängige Kontrolle, dünn besetzt (scipy)
python kgt/kgt_bilder.py                                # Bilder (matplotlib)
```

Alle Werte aus `Parameter` lassen sich im Aufruf ändern, z. B. `--stellung 0 --gaenge 7 --fuehrung_spiel 0.1`.
Rechenzeit mit `FEM.py` (dünnbesetzte Matrizen, 2 Kerne, 13 Iterationen):

| Netz | Freiheitsgrade | Elementschleife je Iteration | Lösen je Iteration | Gesamt |
|---|---|---|---|---|
| grob | 8 049 | 9 s | 0,4 s | 2 min |
| mittel | 55 815 | 80 s | 30 s | 25 min |

Der Speicherbedarf beim groben Netz liegt bei 0,3 GB.

## Schritt 1: Netz

![Modell](bilder/bild1_modell.png)

- Spindel: glatter Zylinder Ø 34,5 mm (Kern) zwischen den Axiallagern bei z = ±218,2 mm
- Kolben: Rohr Ø 55,5 / 170 mm, Länge 274 mm, Mitte bei z = `stellung`
- Die Rillen sind nicht vernetzt. Das ist etwas zu weich, weil die Gewindestege fehlen.

**Weiter an Schritt 2:** 2414 Strukturknoten, 1632 Hexaeder

## Schritt 2: Federn auf den Kugeln

- 67 Kugeln auf der Schraubenlinie (rechtsgängig), Abstand 26,5°, mittig im Kolben
- Federenden = Kontaktpunkte unter 45°, Länge 10,5 mm = Kugeldurchmesser
- Kennlinie `Q = 335000 · δ^1,5` (N, mm), nur Druck, beide Kontakte enthalten
- 268 Kopplungen auf die Knoten im Einflussradius (8 mm), mindestens 4 Knoten

**Geprüft vor jeder Rechnung:** Stablänge, Moment je Axialkraft = p/2π für jede Feder, positive Elementvolumen

**Weiter an Schritt 3:** 134 Federn, 8046 Freiheitsgrade

## Schritt 3: Lagerung und Last

- Spindelenden: alle Knoten fest. In Wirklichkeit treiben zwei Motoren; das Gesamtmoment ist gleich, die Aufteilung nicht geprüft.
- Führungsbänder: x und y gehalten, axial frei (nimmt auch das Spindelmoment auf)
- Stellung +49 mm (Hubende, Einlenken)
- `axial`: 166 kN gleichmäßig am Umfang in Kolbenmitte, zum Vergleich mit dem Balkenmodell
- `zahn`: 166 kN axial und 57 kN Trennkraft am Zahneingriff, 53,8 mm neben der Achse, Kippmoment 11,7 kNm

## Schritt 4: Ergebnis

![Kugelkräfte](bilder/bild2_last.png)

| | Kraft mittig | Zahnkraft | Soll |
|---|---|---|---|
| Axialkraft über die Kugeln | 166,0 kN | 166,0 kN | 166 kN |
| Spindelmoment | 449,1 Nm | 449,1 Nm | F·p/2π = 449,1 Nm |
| Mittlere Kugelkraft | 3,53 kN | 3,53 kN | 3,53 kN |
| **Höchste Kugelkraft** | **4,52 kN** | **4,49 kN** | Balkenmodell 4,25 kN |
| Führungskräfte | ca. 0 | 79 / 22 kN | Auslegung ca. 80 kN |

Der wellige Verlauf mit einer Periode je Gang fehlt im Balkenmodell, weil es Biegung und Umfangsrichtung nicht kennt.

### Kraftpfeile in ParaView

Die `.vtu` in `kgt/ergebnisse` enthält je Feder den Vektor `Spring_Force` (Kraft auf den Kolben, die Spindel erhält
die Gegenkraft).

1. `Threshold` auf `Axial_Force` von -10000 bis -1: nur tragende Federn
2. `Cell Centers`
3. `Glyph`: Typ `Arrow`, `Orientation Array` und `Scale Array` = `Spring_Force`, `Scale Factor` 0.004 (4 mm je kN),
   `Glyph Mode` = `All Points`, einfärben nach `Spring_Force` (Betrag)
4. Ausgangsnetz mit `Opacity` 0.2 dazu einblenden

## Schritt 5: Energie

![Spiel und Energie](bilder/bild3_spiel_energie.png)

| Elastische Energie | Kraft mittig | Zahnkraft |
|---|---|---|
| Spindel | 7,6 J | 7,6 J |
| Kolben | 0,6 J | 1,8 J |
| Kugeln | 4,6 J | 4,6 J |

Kontrolle: Σ Kraft · Weg = 2 · U(Struktur) + Σ Q · δ, erfüllt bis auf 1e-9 (relativ).

## Schritt 6: Führungsspiel

Mit `--fuehrung_spiel` legt sich der Kolben schräg an die Bänder an (vorgegebene Schrägstellung, volles Spiel ausgenutzt).

| Spiel, radial | 0 | 0,05 | 0,10 | 0,15 mm |
|---|---|---|---|---|
| Höchste Kugelkraft | 4,49 | 4,77 | 5,32 | 5,88 kN |

Diese Reihe stammt aus `kgt_kontrolle.py`.

## Schritt 7: Absicherung

- `FEM.py` und `kgt_kontrolle.py` (eigene Elemente, Kopplungen und Löser, gleiches Netz) stimmen überein:
  höchstens 2e-5 N Unterschied je Kugel, auch mit dem mittleren Netz.
- `FEM.py` braucht 12 Newton-Korrekturen, am Ende quadratische Konvergenz.

| Höchste Kugelkraft [kN] | Kraft mittig | Zahnkraft | Zahnkraft, Spiel 0,1 |
|---|---|---|---|
| grob, Radius 8 mm | 4,52 | 4,49 | 5,32 |
| mittel (55 800 FG), Radius 8 mm | 4,52 | 4,48 | 5,15 |
| mittel, Radius 5 mm | 4,45 | 4,41 | 5,13 |

Einzelne Kugeln weichen zwischen grob und mittel um bis zu 0,3 kN ab. Für Spannungen ist das grobe Netz nicht geeignet.

## Grenzen

Statisch, linear-elastische Bauteile, ohne Reibung, Steigungsfehler, Kugelrückführung und Lagernachgiebigkeit.
Ohne Zahnlücken ist der Kolben zu steif. Führungsbänder sind starr.
