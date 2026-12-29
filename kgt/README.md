# KGT-Modell mit Hertz-Federn

FE-Modell des Kugelgewindetriebs (17-mm-Variante) für den Simple-FEM-code: Spindel und Kolben aus `C3D8`,
je Kugel zwei gekreuzte Federn (`T3D2` + `*HERTZ`), Anbindung über verteilte Kopplungen (RBE3).
Teil 1 bis 4 rechnen mit festem Druckwinkel (`--rille fest`, Standard), Teil 5 beschreibt das Federmodell mit
veränderlichem Druckwinkel (`--rille bogen`).

Es gibt zwei Modelle:

1. `kgt_modell.py`: nur der KGT, Kolben als **glattes Rohr**, Zahnkraft vorgegeben (Schritte 1 bis 7)
2. `kgt_verzahnung.py`: Gesamtmodell mit **Kolbenverzahnung, Zahnkontakt und Segmentwelle** (Teil 2)

Beides sind Entwurfsrechnungen, kein Festigkeitsnachweis.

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
Ohne Zahnlücken ist der Kolben zu steif (siehe Teil 2). Führungsbänder sind starr.

# Teil 2: Gesamtmodell mit Verzahnung und Segmentwelle

```
python kgt/kgt_verzahnung.py --rechnen                    # Mittenstellung, Elementschleife von FEM.py
python kgt/kgt_verzahnung.py --rechnen --lenkwinkel 45
python kgt/kgt_verzahnung.py --rechnen --fuehrung_spiel 0.1
python kgt/kgt_verzahnung.py --rechnen --schnell --netz fein
python kgt/kgt_verzahnung_bilder.py
```

`--schnell` berechnet die linear-elastischen Hexaeder nur einmal. `FEM.py` und die Elemente bleiben unverändert,
das Ergebnis ist gleich (Unterschied je Kugel unter 1e-7 N).

| Netz | Freiheitsgrade | FEM.py normal | mit `--schnell` |
|---|---|---|---|
| grob | 54 147 | 11 min | 1 bis 2 min |
| fein | 102 807 | nicht gerechnet | 7 min |

## Schritt 1: Geometrie und Netz

![Gesamtmodell](bilder/bild4_gesamtmodell.png)

- Verzahnungsgesetz und Maße aus der Auslegung (17-mm-Variante): i = 22,8 bis 23,5, Modul 12, α = 19°, 3 Zähne
- Kolbenflanken eben, Segmentflanke als deren Einhüllende, Fußausrundungen auf beiden Seiten
- Wellendurchmesser 85 mm, Hals 77 mm, Zahnbreite 115 mm
- Ein Knoten der Segmentflanke liegt immer genau am Kontaktpunkt des Lenkwinkels. Sonst entstünde durch die
  Facetten ein Spalt von einigen hundertstel Millimetern.
- Vereinfacht: ohne Konus (1,5°), Kopfrücknahme, Verdreh- und Führungsnuten, Kerbverzahnung. Der Kolben ist oben
  bei x = 80 mm abgeflacht, damit die Hexaeder nicht entarten.

**Weiter an Schritt 2:** 14 256 Hexaeder (grob), Flanken als Kontaktflächen

## Schritt 2: Kontakt

- Node-to-Surface-Kontakt des Codes, Segmentflanke = Slave, Kolbenflanke = Master, ein Kontaktpaar je Zahn
- Penalty 5e6 N/mm je Knoten (Eindringung 5 µm), reibungsfrei
- Startwerte: 1 µm Eindringung und 1 µm Federvorspannung, sonst wäre die erste Iteration singulär

**Weiter an Schritt 3:** geschlossener Kraftfluss vom Hebel bis zum Axiallager

## Schritt 3: Lagerung und Last

- Last am Lenkstockhebel (y = -150 mm): Moment F·r = 10,24 kNm (0°) bzw. 10,55 kNm (45°) und die zugehörige
  Hebelkraft bei 220 mm Hebellänge. Richtung der Hebelkraft (gleichsinnig zur Zahnkraft) ist angenommen.
- Radiallager bei y = ±80,5 mm als starre Ringe, Drehung frei
- Spindel, Führungsbänder und Federn wie in Teil 1

## Schritt 4: Ergebnis

![Spannung](bilder/bild5_spannung.png)

![Kugeln](bilder/bild6_kugeln_verzahnung.png)

| Netz grob | 0° | 45° | Soll |
|---|---|---|---|
| Zahnkraft axial / radial | 166,0 / 57,2 kN | 166,0 / 57,3 kN | 166 / 57,2 kN |
| Höchste Kugelkraft | 4,86 kN | 4,46 kN | glattes Rohr 4,34 / 4,49 kN |
| dito, Führungsspiel 0,1 mm | 6,07 kN | 4,96 kN | glattes Rohr 5,13 / 5,32 kN |
| Führungskräfte | 70 / 13 kN | 77 / 20 kN | |
| Radiallager Hebelseite / Gegenseite | 159 / 62 kN | 163 / 60 kN | |

In der Mittenstellung liegt die am höchsten belastete Kugel (Nr. 7) im ersten Gang nahe der äußeren Zahnlücke.

## Schritt 5: Lastverteilung über der Zahnbreite und Energie

![Breite und Energie](bilder/bild7_breite_energie.png)

- Die Last ist auf der Hebelseite 1,9-mal so hoch wie im Mittel. Ohne Hebelkraft ändert sich das kaum (1,94),
  sie ist also nicht die Ursache. Naheliegend ist die Verdrehung der Welle, die nur auf der Hebelseite gehalten wird.
- Die Auslegung rechnet mit einem Faktor von 1,1.
- Elastische Energie: 38,6 J (0°) und 38,5 J (45°), davon 22 bis 24 J in der Segmentwelle

## Schritt 6: Absicherung

| | 0° grob | 0° fein | 45° grob | 45° fein |
|---|---|---|---|---|
| Höchste Kugelkraft [kN] | 4,86 | 4,89 | 4,46 | 4,46 |
| Zug im Zahnfuß Kolben [MPa] | 277 | 348 | 133 | 145 |
| Zug im Zahnfuß Segment [MPa] | 300 | 351 | 190 | 236 |

- Kugelkräfte und Lastverteilung sind netzunabhängig genug. **Die Zahnfußspannungen sind es nicht**, sie steigen mit
  feinerem Netz noch an.
- Gleichgewicht und Energiebilanz sind erfüllt (relativ 1e-8).
- Die Flankenpressung lässt sich aus diesem Netz nicht ablesen: Die Hertzsche Kontaktbreite ist kleiner als ein Element.
  Sie wird deshalb in Schritt 7 aus der Linienlast berechnet.

## Schritt 7: Tragbilder und Flankenpressung

```
for w in -45 -37.5 -30 -26 -22.5 -19 -15 -7.5 0 7.5 10 12.5 15 22.5 30 37.5 45; do
  python kgt/kgt_verzahnung.py --lenkwinkel=$w --rechnen --schnell --ordner ergebnisse_winkel
done
python kgt/kgt_verzahnung.py --lenkwinkel 45 --netz fein --rechnen --schnell
python kgt/kgt_tragbild.py ergebnisse_winkel kgt/ergebnisse/verzahnung_45_fein.json
```

Linienlast w(y) aus dem FE-Modell, Pressung nach Hertz (Zylinder gegen Ebene): `p0 = sqrt(w E* / (pi rho))`.

![Tragbilder](bilder/bild8_tragbild.png)

![Pressung bei 45 Grad](bilder/bild9_pressung_45.png)

| Lenkwinkel | Tragende Zähne (Anteil) | Höchste Pressung |
|---|---|---|
| 0° | Zahn 2 | 1819 MPa |
| 12,5° | Zahn 2 (87 %), Zahn 1 (13 %) | **2540 MPa** |
| 15° | Zahn 1 und 2 (je rund 50 %) | 2309 MPa |
| 45° | Zahn 1 | 2218 MPa (Netz fein: 2213 MPa) |

- Zulässig sind laut Auslegung 2400 MPa. Bei 12,5° sind es 6 % mehr.
- Bei 22,5° ergeben sich an Zahn 2 rechnerisch 3439 MPa, 0,7 mm unter dem Kolbenzahnkopf. Dort ist in der Auslegung
  eine Kopfrücknahme vorgesehen, die im Modell fehlt.
- Kontakt an Zahnkanten (z. B. Zahn 1 bei 12,5°) ist mit Hertz nicht bewertbar und nur als Kraft enthalten.
- Gerechnet ist eine Lastrichtung.

## Grenzen

Wie Teil 1, dazu: starre Radiallager, Zahnform ohne Korrekturen.

# Teil 3: Gegenprobe der Kugelkräfte mit einem Mehrkörpermodell (MBS)

```
python kgt/kgt_mbs.py --lastfall zahn --stellung 49 --spiel 0.1
python kgt/kgt_mbs_vergleich.py          # Vergleich und Bilder, rund 3 min
```

**Modell:** 67 Kugeln als eigene Körper mit je zwei Kontakten zur Spindel- und Kolbenrille, Kolben starr
(6 Freiheitsgrade), Spindel als elastischer Balken, Führungsbänder als Anschlag mit Spiel. Zeitintegration mit
Lastrampe bis zum stationären Zustand. Kein Teil des Simple-FEM-code wird benutzt.

![Vergleich](bilder/bild10_mbs_vergleich.png)

| Höchste Kugelkraft [kN] | FE glattes Rohr | MBS, 45° fest | MBS, Druckwinkel frei | FE verzahnt |
|---|---|---|---|---|
| Mitte, ohne Kippmoment | 4,39 | 4,41 | 3,98 | |
| Mitte, Zahnkraft | 4,34 | 4,41 | 3,98 | 4,86 |
| Mitte, Zahnkraft, Spiel 0,1 mm | 5,13 | 4,93 | 4,56 | 6,07 |
| Hubende, Zahnkraft | 4,50 | 4,65 | 4,20 | 4,46 |
| Hubende, Zahnkraft, Spiel 0,1 mm | 5,32 | 5,14 | 4,60 | 4,96 |

- Mit gleichem Druckwinkel weicht die höchste Kugelkraft höchstens 4 % ab, einzelne Kugeln im Mittel um 80 bis 110 N
  und höchstens um 0,6 kN.
- Die Hertz-Konstante ergibt sich unabhängig zu 335 400 (FE: 335 000).
- Der höhere Wert bei verzahntem Kolben in der Mitte kommt aus der Nachgiebigkeit über der Zahnlücke. Ein starrer
  Kolben kann ihn nicht zeigen, er ist also durch das MBS **nicht** bestätigt.

![Dynamik](bilder/bild11_mbs_dynamik.png)

- Unter Last steigt der Druckwinkel von 45° auf 47 bis 55°, weil Kugel und Rille fast gleich gekrümmt sind. Die Federn
  im FE-Modell halten 45° fest und überschätzen die höchste Kugelkraft dadurch um etwa 8 bis 12 %.

# Teil 4: Axiallager und elastisches Gehäuse

```
python kgt/kgt_verzahnung.py --axiallager_c 2500 --rechnen --schnell                      # nur Axiallager, rund 1 min
python kgt/kgt_verzahnung.py --axiallager_c 2500 --fuehrung bohrung --rechnen --schnell   # mit Gehäuse, rund 10 min
python kgt/kgt_gehaeuse_bilder.py                                                         # Bilder (0° und 45° nötig)
```

## Schritt 1: Axiallager als Federn

Je Spindelende ein Stabelement mit c = EA/L zwischen Stirnfläche und Festpunkt.

**Annahme: c = 2500 N/µm je Lager.** Es liegt kein Datenblatt für das wirkliche Lager vor. Bezug ist ein
Nadel-Axial-Zylinderrollenlager der Größe 35 × 85 mm (INA ZARN3585-TV: 3500 N/µm, C0a 265 kN). Abgemindert, weil die
Betriebslast die Vorspannung von rund 27 kN übersteigt und Mutter und Sitz mitfedern.

| c je Lager [N/µm] | Kolbenweg bei 166 kN [mm] | Steifigkeit [N/µm] | Energie der Lager [J] |
|---|---|---|---|
| starr | 0,167 | 990 | 0 |
| 3500 | 0,191 | 869 | 2,0 |
| **2500** | **0,201** | **827** | **2,8** |
| 1500 | 0,223 | 745 | 4,6 |

Lagerkräfte: 86 und 80 kN in der Mitte, 71 und 95 kN bei 45°. Die Kugelkräfte ändern sich durch die Lager nicht.

## Schritt 2: Gehäuse

`gehaeuse_netz.py`: Rohr mit 11 mm Wand, Fenster und Kammer für die Segmentwelle, zwei Böcke zum Rahmen (dort fest),
C3D8, E = 169 GPa, ν = 0,275. Zwischen Kolben und Bohrung sitzen radiale Druckfedern mit Spiel (`*HERTZ` mit
delta_0 = −Spiel, k = 10⁶ N/mm je Knoten). Eine Passfeder hält den Kolben gegen Verdrehen.

![Gehäuse](bilder/bild12_gehaeuse.png)

## Schritt 3: Ergebnis

| 166 kN, c = 2500 N/µm | Starre Bänder 0° | Gehäuse 0° | Starre Bänder 45° | Gehäuse 45° |
|---|---|---|---|---|
| Höchste Kugelkraft [kN] | 4,85 | **6,53** | 4,41 | **5,26** |
| Statische Sicherheit S₀ der Kugeln (Ziel 1,5) | 1,42 | **1,05** | 1,56 | **1,31** |
| Kolbenweg axial [mm] | 0,201 | 0,203 | 0,199 | 0,201 |
| Kippen des Kolbens [mrad] | 0,01 | 0,73 | 0 | 1,10 |
| Größte Verschiebung des Gehäuses [mm] | – | 0,17 | – | 0,22 |
| Energie im Gehäuse [J] | – | 2,3 | – | 4,4 |

![Kräfte](bilder/bild13_gehaeuse_kraefte.png)

- Der Kolben trägt fast nur an einem Ende. Er kippt durch das Spiel und das nachgebende Gehäuse.
- Spiel 0,022 statt 0,062 mm (0°): höchste Kugelkraft 5,85 kN, Kippen 0,41 mrad.
- Das MBS mit starrer Bohrung ergab nur 4,0 bis 4,3 kN. Dort fehlen die Nachgiebigkeit von Gehäuse und Kolben, und der
  Druckwinkel ist frei (8 bis 12 % weniger).

## Schritt 4: Absicherung

- Kraft mal Weg und Energiebilanz stimmen auf 4·10⁻⁸ überein.
- Kontaktsteifigkeit der Bohrung von 10⁶ bis 10⁷ N/mm je Knoten: Kugelkraft ändert sich um unter 2 % (kleines Modell).
  Der Wert 10⁷ erfüllt dabei die Newton-Schranke nicht mehr.

## Grenzen

- Das Gehäuse trägt nur den Kolben. Axial- und Radiallager stützen sich noch am starren Festpunkt ab.
- Die Pressung an der Kolbenkante ist mit diesem Netz nicht auswertbar.
- Der Nachweis der Gehäusefestigkeit ist nicht enthalten. Das Gehäuse ist kein Konstruktionsstand für den Guss.
- Ein Netz, eine Lastrichtung.

# Teil 5: Federmodell mit veränderlichem Druckwinkel

```
python kgt/kgt_modell.py --lastfall zahn --rille bogen --rechnen
python kgt/kgt_verzahnung.py --axiallager_c 2500 --fuehrung bohrung --rille bogen --rechnen --schnell
python kgt/kgt_rille_bilder.py          # Bilder, beide Federmodelle bei 0° und 45° nötig
```

## Schritt 1: Was ist anders?

Unter Last wandert der Kontaktpunkt in der Rille, der Druckwinkel steigt. Das bisherige Element hält 45° fest.

| | `--rille fest` | `--rille bogen` |
|---|---|---|
| Element | `element_spring.py`, `*HERTZ` | `element_spring_groove.py`, `*HERTZ, TYPE=GROOVE` |
| Federknoten | Kontaktpunkte, Abstand d = 10,5 mm | Krümmungsmitten der Rillen, Abstand A₀ = 2r − d = 0,42 mm |
| Einfederung | `delta = -t . (u2-u1)` | `a = P (X2+u2-X1-u1)`, `delta = abs(a) - A0` |
| Richtung | `t` konstant | `t = a/abs(a)`, folgt den Verschiebungen |
| Kraft auf den Kolben | `+F t` | `-F t` |
| Steifigkeit | `F' t x t` | `F' t x t + F/abs(a) (P - t x t)` |
| Kraftgesetz | `F = k delta^1.5` | gleich, gleiches k |
| Kopplung an die Laufbahn | Knoten um den Kontaktpunkt | dieselben Knoten |

`P = I - s x s` blendet die Richtung s längs der Rille aus. Dort rollt die Kugel, es wirkt keine Kraft. s folgt aus
Gewindeachse und Steigung, beide stehen in der zweiten Datenzeile von `*HERTZ, TYPE=GROOVE`.

## Schritt 2: Annahmen

- Schmiegung r/d = 0,52 für Spindel und Kolben (r = 5,46 mm), **angenommen**, keine Zeichnungsangabe.
- Unbelasteter Druckwinkel 45°, k = 335 000 N/mm^1,5 wie bisher (mit 0,52 bestimmt).
- Reibung, Masse und Käfigkräfte der Kugeln fehlen. Die Laufbahnkante ist nicht abgebildet.

## Schritt 3: Kugelkräfte

![Kugelkräfte](bilder/bild14_federmodell_kugelkraefte.png)

| 166 kN, Axiallager 2500 N/µm | fest | bogen | Änderung |
|---|---|---|---|
| Gehäuse, 0°: höchste Kugelkraft [kN] / S₀ | 6,53 / 1,05 | **6,13 / 1,12** | −6 % |
| Gehäuse, 45° | 5,26 / 1,31 | **4,92 / 1,40** | −6 % |
| Starre Bänder, 0° | 4,85 / 1,42 | 4,46 / 1,54 | −8 % |
| Starre Bänder, 45° | 4,41 / 1,56 | 4,00 / 1,72 | −9 % |
| Mittlere Kugelkraft (Gehäuse, 0°) [kN] | 3,53 | 3,23 | −8 % |
| Kolbenweg axial (Gehäuse, 0°) [mm] | 0,203 | 0,195 | −4 % |

![Druckwinkel](bilder/bild15_druckwinkel.png)

- Der Druckwinkel stellt sich auf 49 bis 54° ein.
- Im Gehäuse sinkt die Spitze weniger als der Mittelwert. Sie kommt vom Kippen des Kolbens, das bleibt gleich
  (0,72 statt 0,73 mrad).
- Energie in den Kugeln (Gehäuse, 0°): 4,05 statt 4,69 J. Alle anderen Anteile ändern sich um höchstens 0,05 J.

**Einfluss der Schmiegung** (starre Bänder, 0°): Mit 0,54 und dafür passendem k = 266 057 ergeben sich 4,44 statt
4,46 kN bei 48 bis 49,5°. Die Spitze ist hier unempfindlich, der Kolbenweg steigt von 0,193 auf 0,206 mm.

## Schritt 4: Absicherung

- Handrechnung einer Kugel, Tangente gegen Differenzenquotient, Grenzfall sehr weiter Rille gleich `*HERTZ`:
  `tests/test_springs_groove.py`.
- Spindelmoment gleich F·p/2π, Kraft mal Weg gleich Energiebilanz (Abweichung unter 4·10⁻⁸).
- MBS mit freiem Druckwinkel, glatter Kolben mit Zahnkraft:

| Höchste Kugelkraft [kN] | FE fest | FE bogen | MBS bogen | Winkel FE | Winkel MBS |
|---|---|---|---|---|---|
| Mitte | 4,34 | 3,96 | 3,98 | 49,6–52,3° | 49,2–51,9° |
| Hubende | 4,49 | 4,03 | 4,20 | 49,6–52,5° | 49,3–52,1° |

## Output für den nächsten Schritt

`druckwinkel_1` in der `.json` (je Kugel), `Q1` und `Spring_Force` in der `.vtu` mit der aktuellen Kraftrichtung.

## FE-Bilder

```
python kgt/kgt_fe_bilder.py [Ergebnisordner] [Lenkwinkel]     # rund 10 s, ohne vtk
```

Mittelstellung im Gehäuse, 166 kN, `--rille bogen`, Verformung 50-fach. Knotenspannungen gemittelt, grobes Netz:
Zahnfuß und Kontaktflächen sind nicht netzkonvergent und nicht zum Nachweis geeignet.

![Schnitt](bilder/fe_0_1_schnitt_mises.png)
![Verschiebung](bilder/fe_0_2_schnitt_uz.png)
![Kolben](bilder/fe_0_3_kolben.png)
![Segmentwelle](bilder/fe_0_4_segmentwelle.png)
![Kugeln](bilder/fe_0_5_kugeln.png)
![Gehäuse](bilder/fe_0_6_gehaeuse.png)

## Kontaktdruck auf der Gehäuseinnenwand

```
python kgt/kgt_bohrung_druck.py [Ergebnisordner]     # 0° und 45° mit Gehäuse, Axiallager 2500, --rille bogen
```

Druck = Kraft der Spaltfeder durch die zugehörige Fläche am Kolbenmantel. 166 kN, Spiel 0,062 mm, reibungsfrei.

![Abwicklung](bilder/druck_abwicklung.png)

| | Kraft [kN] | Spitze an der Kante [MPa] | Mittel über rund 25 mm am Kolbenende [MPa] |
|---|---|---|---|
| 0°, Ende −z (gegenüber Segment) | 77 | 134 | 40 |
| 0°, Ende +z (Segmentseite) | 12 | 34 | 31 |
| 45°, Ende −z | 91 | 129 | 26 |
| 45°, Ende +z | 22 | 76 | 36 |

Kraft: Summe der Beträge. Mittel: ungünstigste Mantellinie.

**Güte:** Mit 2,5-facher Kontaktsteifigkeit (0°, −z) steigt die Spitze von 134 auf 155 MPa, das Mittel über 25 mm von
40 auf 45 MPa, die höchste Kugelkraft ändert sich um 0,5 %. Die Spitze sitzt auf einer scharfen Kante und hängt vom
Netz ab, sie ist kein Auslegungswert. Fase oder Balligkeit am Kolbenende sind nicht modelliert.

![0°, gegenüber Segment](bilder/druck_0_unten.png)
![0°, Segmentseite](bilder/druck_0_oben.png)
![45°, gegenüber Segment](bilder/druck_45_unten.png)
![45°, Segmentseite](bilder/druck_45_oben.png)

## Einfluss des Spiels in der Bohrung

```
python kgt/kgt_verzahnung.py --lenkwinkel 45 --axiallager_c 2500 --rille bogen --fuehrung bohrung \
       --bohrung_spiel 0.022 --rechnen --schnell
python kgt/kgt_spiel_bilder.py [Ergebnisordner]
```

Radiales Spiel, Ø170: H7/f7 = 0,022 bis 0,062 mm, H7/g6 = 0,007 bis 0,040 mm. 166 kN, sonst unverändert.

![Spiel](bilder/bild16_spiel.png)

| Spiel radial [mm] | 0,062 | 0,040 | 0,022 | 0,007 |
|---|---|---|---|---|
| Höchste Kugelkraft 0° [kN] / S₀ | 6,13 / 1,12 | 5,76 / 1,19 | 5,45 / 1,26 | 5,19 / 1,33 |
| Höchste Kugelkraft 45° [kN] / S₀ | 4,92 / 1,40 | 4,67 / 1,47 | 4,44 / 1,55 | 4,30 / 1,60 |
| Kippen 0° / 45° [mrad] | 0,72 / 1,10 | 0,55 / 0,88 | 0,41 / 0,69 | 0,31 / 0,53 |
| Kontaktdruck 0°, Mittel über rund 25 mm [MPa] | 40 | 37 | 32 | 28 |

- Das Ziel S₀ = 1,5 wird bei 45° ab rund 0,03 mm erreicht, in der Mitte mit keinem Spiel.
- Restliches Kippen bei kleinem Spiel kommt aus der Nachgiebigkeit des Gehäuses. Mit starren Führungsbändern sind es
  in der Mitte 4,46 kN.
- Bei 45° entsteht mit kleinem Spiel zusätzlich Druck an der Kante der Zahnlücke (z = 73 mm, −46°), rechnerisch bis
  204 MPa bei 0,007 mm. Der Wert gehört zu einem Knoten mit nur 4 mm² Fläche und ist stark netzabhängig.
- Kraft mal Weg und Energiebilanz stimmen in allen Fällen auf 4·10⁻⁸ überein.
- Nicht enthalten: Wärmedehnung, Formabweichung und Verzug der Bohrung, Schmierspalt. Sie begrenzen das Spiel nach unten.

![Kugelkräfte](bilder/bild17_spiel_kugelkraefte.png)

# Teil 6: Auslegung und Optimierung mit Vorgaben

Verbindet die Auslegung (Kräfte, Verzahnung, Zahnfuß, Segmentwelle) mit den Modellen aus Teil 1 bis 5. Jede Größe ist
entweder **Vorgabe** oder **frei** in einem Bereich.

```
python kgt/optimierung.py kgt/vorgaben.ini --nur-start                # nur die Vorgaben bewerten, rund 40 s
python kgt/optimierung.py kgt/vorgaben.ini --ordner kgt/ergebnisse/opt   # suchen, rund 20 bis 30 min
python kgt/optimierung.py --aus kgt/ergebnisse/opt/beste.json --fe 0 45  # mit FEM.py nachrechnen
```

## Schritt 1: Vorgaben (`vorgaben.ini`)

```
steigung = 17                  # Vorgabe
modul    = 10 .. 13.5 / 0.25   # frei: von .. bis / Schrittweite
```

Im Abschnitt `[grenzen]` stehen die zulässigen Werte, in `[ziel]` entweder `festigkeit` (größte Auslastung minimieren)
oder `bauraum` (Achsabstand und Kolbenlänge minimieren, alle Auslastungen höchstens 1). Alle Größen und ihre
Standardwerte stehen in der Klasse `Auslegung` (`auslegung_modell.py`). Fertige Beispiele: `vorgaben_steigung.ini`,
`vorgaben_gaenge.ini`.

## Schritt 2: Schnelles Modell (`auslegung_modell.py`)

| Nachweis | Modell | Annahme für den Grenzwert |
|---|---|---|
| Kugeln | Gleichgewicht in Mitte und am Anschlag: 3D-Kolbennetz, Spindel als Balken, Kugeln mit freiem Druckwinkel, Bohrung mit Spiel und Nachgiebigkeit des Gehäusenetzes | S₀ ≥ 1,5, 6,88 kN je Kugel bei S₀ = 1 |
| Flanke | Hertz über den ganzen Lenkwinkel, Lastspitze 1,9 aus dem FE-Modell | 2400 MPa |
| Zahnfuß | ebenes FE-Modell, 8-Knoten-Elemente, 1,1-fache Last | 500 MPa Zug |
| Segmentwelle | Biegung und Torsion am Hals, ohne Kerbwirkung | 425 MPa |
| Führung | Mittel über rund 25 mm am Kolbenende | 40 MPa |

Die Zahnmaße (Kopf, Fuß, Ausrundungen) wachsen mit dem Modul und treffen bei m = 12 die 17-mm-Variante. Achsabstand,
Gehäuselänge, Lagerabstand und k der Kugeln folgen aus den übrigen Größen.

## Schritt 3: Suche (`optimierung.py`)

Differential Evolution auf dem Raster der Schrittweiten. In der Suche ist der Kolben starr (rund 1 s je Variante), die
Wirkung seiner Verformung auf die Kugelkraft beschreibt ein linearer Ansatz. Der Ansatz stammt aus einer Stichprobe mit
elastischem Kolben und wird an den besten Varianten verbessert. Der ausgegebene Endwert ist immer mit elastischem Kolben
gerechnet. Ausgabe: `bericht.md`, `optimierung.png`, `varianten.csv`, `beste.json`.

## Schritt 4: Ergebnisse (Spiel 0,040 mm, Wand 11 mm)

| | Start | A: nur Zahnform, D_pw, Kolbenlänge | B: zusätzlich Steigung | **D: zusätzlich Gänge** |
|---|---|---|---|---|
| Steigung / tragende Gänge | 17 / 5 | 17 / 5 | 20 / 5 | **17 / 7** |
| Modul, α, x | 12, 19°, 0,71 | 10,75, 20,5°, 0,64 | 12, 18,5°, 0,78 | 11,25, 20,5°, 0,82 |
| Zahnbreite / D_pw / Kolbenlänge [mm] | 115 / 45 / 274 | 118 / 52 / 334 | 112 / 53 / 324 | 121 / 46 / 314 |
| Achsabstand [mm] | 117,4 | 118,1 | 133,1 | 117,9 |
| Kugelkraft Mitte, schnelles Modell [kN] | 5,90 | 5,27 | 4,77 | 4,37 |
| **Kugelkraft Mitte, FEM.py [kN] / S₀** | 5,76 / 1,19 | 5,56 / 1,24 | 4,94 / 1,39 | **4,65 / 1,48** |
| Flankenpressung [MPa] | 2536 | 2493 | 2401 | 2234 |
| Zug Zahnfuß Segment / Kolben [MPa] | 388 / 339 | 471 / 352 | 364 / 301 | 371 / 326 |
| Größte Auslastung (schnelles Modell) | 1,29 | 1,15 | 1,04 | **0,95** |

![Optimierung](bilder/bild18_optimierung.png)

Kugelkraft bei 45° mit FEM.py, Variante D: 3,86 kN, S₀ = 1,78 (schnelles Modell 3,81 kN).

## Schritt 5: Absicherung

- Elastischer Kolben gegen FEM.py: Kugelkraft bei den nachgerechneten Fällen im Mittel 3 % zu niedrig, darum der
  Zuschlag `k_modell` = 1,03. Danach liegt das Ergebnis der Optimierung noch 5 bis 6 % unter FEM.py. Eine Suche nutzt
  Modellfehler aus, deshalb gehört die Nachrechnung mit FEM.py immer dazu.
- Flankenpressung bei 0° aus der FE-Linienlast: 1745 gegen 1742 MPa (D), 1725 gegen 1796 MPa (A). Größtwert beim
  Startentwurf 2536 gegen 2540 MPa.
- Zahnfuß gegen die frühere 2D-Auslegung der 17-mm-Variante: Segment 388 gegen 379 MPa, Kolben 339 gegen 381 MPa (11 %
  zu niedrig).
- Kraft mal Weg gleich Energiebilanz in den FE-Rechnungen (Abweichung unter 6·10⁻⁸).

## Grenzen

- Die Grenzwerte sind Annahmen. Werkstoff, Wärmebehandlung und Lastkollektiv sind nicht festgelegt.
- Nicht enthalten: Dauerfestigkeit, Bordsteinstoß, Lebensdauer des KGT, Reibung, Kugelrückführung, Knicken der Spindel,
  Festigkeit von Gehäuse und Lagern.
- Die Zahnbreite ist auf 1 mm unter der Kolbensehne begrenzt, Flankenkorrekturen fehlen.
- Eine Suche findet eine gute, nicht nachweislich die beste Variante.
