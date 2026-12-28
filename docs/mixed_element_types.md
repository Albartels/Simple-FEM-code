# Unterschiedliche Elementtypen in einer Rechnung

Analyse der Schwierigkeiten und Umsetzungsplan für den Simple-FEM-code.
Stand: `T3D2` ist umgesetzt und mit `C3D8` kombinierbar. Erledigt sind dafür A1-A6, E1, E2 und aus Schritt 3 der Typ `T3D2`.
Zusätzlich gibt es für `T3D2` das Materialgesetz `*HERTZ` (nichtlineare Feder, z.B. als Ersatz für Kugeln, siehe README).
Offen sind B1-B3 (erst für Dreieck, Tetraeder und Keil nötig), C1 (bisher nur eine Warnung) und die Schritte 2, 4, 5, 6.
Die Abschnitte 1 und 2 beschreiben den Zustand vor dem Umbau.

## 1. Kurzfassung

- Die drei vorhandenen Typen lassen sich nicht sinnvoll mischen: `T1D2` ist 1D, `CPE4` 2D, `C3D8` 3D.
  Es braucht also **zwei** Dinge: die Verallgemeinerung der Datenstruktur und **neue Elementtypen** gleicher Raumdimension.
- Das Kernproblem: `nen`, `nqp`, `nst` sind globale Größen des Modells, müssen aber Eigenschaften des einzelnen Elements werden.
- Die Elementroutine `element_linear_elastic` bekommt `nen` und `nqp` bereits als Argumente und kann unverändert bleiben.
  Ein Prototyp (nicht im Repository) mit `CPE3` + `CPE4` erfüllt den Patch-Test bis auf Maschinengenauigkeit
  (Verschiebungsfehler 4e-20, Streuung der Spannung 4e-16 bei |sigma| = 1).
- In 2D sind alle Elementkanten 2-Knoten-Linien: Tie, Kopplung und Kontakt brauchen dort nur die Kantentabelle der neuen Elemente.
  In 3D entstehen Dreiecksflächen; dort liegt der größte Aufwand.

## 2. Schwierigkeiten

"Geprüft" heißt: das Verhalten wurde durch Ausführen des Codes bestätigt.

### 2.1 Datenstruktur und Assemblierung

| Nr. | Stelle | Problem | Behebung |
|---|---|---|---|
| A1 | `read_inp.py`, `read_inp()` | Mehr als ein Typ wird mit einer Fehlermeldung abgelehnt (geprüft). `ndm`, `nen`, `nqp`, `nst` kommen von diesem einen Typ. | Typ pro Element weitergeben. Nur noch gleiches `ndm` verlangen. |
| A2 | `read_inp.py`, `connectivity` | Rechteckiges numpy-Array; bei verschiedenen Knotenzahlen `ValueError` (geprüft). | Liste von Listen |
| A3 | `get_input.py`, `input_data()` | `cn`, `edof`, `Xe`, `statVar` werden mit globalem `nen`/`nst` angelegt. | `elements[e].nen/nqp/nst/etype` setzen und verwenden |
| A4 | `read_inp.py`, `material` | `Element_type` hängt am Material (pro Section), und die Parameter hängen vom Typ ab (`[E, A]` oder `[E, nu]`). Eine Section mit gemischtem Elset ist nicht darstellbar. | `Element_type` an das Element; pro (Section, Routine) ein Materialeintrag |
| A5 | `assembly.py` | `gdof`, `ue` und der Aufruf der Elementroutine verwenden globales `nen`, `nqp`, `nst`. Ein unbekannter Typ gibt nur eine Meldung aus und assembliert danach die Werte des vorherigen Elements. | Werte aus `elements[e]`; unbekannter Typ: Abbruch |
| A6 | `FEM.py`, `tests/test_tie.py` | Feste Signaturen und Positionen: `read_inp` liefert 24 Werte, Tests greifen über Index zu (`[21]`, `[22]`). | Positionen beibehalten oder Aufrufer und Tests gemeinsam umstellen |

### 2.2 Ansatzfunktionen und Integration

| Nr. | Stelle | Problem | Behebung |
|---|---|---|---|
| B1 | `gaussintegrationdata(ndm,nqp)` | Dimension und Punktzahl legen die Regel nicht eindeutig fest. Für ein Dreieck mit 1 Punkt käme die Viereckregel mit Gewicht 4 statt 0.5 (geprüft). **Stiller Fehler um den Faktor 8**, keine Meldung. | Auswahl über die Elementform (`line`, `tri`, `quad`, `tet`, `wedge`, `hex`) |
| B2 | `shape_function`, Index `a+nqp*q` | Der Index ist nur eindeutig, wenn `nqp>=nen` oder `nqp=1`. Bei `C3D6` (6 Knoten, 2 Punkte) überschreiben sich Werte (4 Kollisionen), ebenso bei 6 Knoten/3 Punkten und 10/4. Bei `nqp>nen>1`, z.B. 4/9, läuft der Index über das Feld hinaus (Index gerechnet). | Felder `shp[q,a]`, `dshp[q,a,i]`, Anpassung in beiden Elementroutinen |
| B3 | `ansatz_function.py` | `sys.exit` mit zwei Argumenten: `TypeError` statt der Fehlermeldung (geprüft). | Text zusammensetzen |

### 2.3 Lasten

| Nr. | Stelle | Problem | Behebung |
|---|---|---|---|
| C1 | `*DLOAD` | Das Elset wird gelesen, aber ignoriert: die Volumenkraft wirkt auf **alle** Elemente (geprüft). **Besteht schon heute**, wird mit mehreren Teilen und Typen aber wichtiger. | `b_vec` pro Element |

### 2.4 Flächen: Tie, Kopplung, Kontakt

In 2D (`CPE3`, `CPE4`) genügt ein Eintrag in `ELEMENT_FACES`. In 3D erzeugen `C3D4` und `C3D6` Dreiecksflächen:

| Nr. | Stelle | Problem | Behebung |
|---|---|---|---|
| D1 | `oriented_faces` | Nur 4-Knoten-Flächen werden nach außen orientiert. | Normale auch für 3 Knoten |
| D2 | `coupling_constraint.tributary_areas` | `IndexError` bei 3 Knoten (geprüft) | Dreiecksfläche ergänzen |
| D3 | `tie_constraint` | Master/Slave als rechteckiges Array; nur 4 Knoten erlaubt, gemischte Flächen geben `ValueError` (beides geprüft). `mortar_quad` mit festen 4x4-Matrizen. | Listen; Ansatz und Projektion je Fläche nach Knotenzahl; `D` und `M` mit variabler Größe |
| D4 | `penalty_contact_nts3d` | Nur 4 Knoten (geprüft); Tangente fest 15x15 | 3-Knoten-Master (12x12), Randabfrage in Dreieckskoordinaten |
| D5 | `penalty_contact_mortar3d` | Nur 4 Knoten (geprüft); vektorisierte Felder `(B,4,3)`, Ableitungen mit komplexem Schritt, Reibungshistorie | Paare nach Flächentyp gruppieren (tri/quad); aufwendigster Punkt |

Der Kontakt mit starren Körpern arbeitet nur mit Slave-Knoten und ist nicht betroffen.

### 2.5 Ausgabe

| Nr. | Stelle | Problem | Behebung |
|---|---|---|---|
| E1 | `create_unstructuredgrid_vtk` | Ein Zelltyp für das ganze Netz (`SetCells`) | `InsertNextCell` pro Element mit eigenem Zelltyp (mit Dreieck/Viereck geprüft) |
| E2 | `output_vtk` | Die Lage von Spannung und Volumen in `statVar` folgt aus `ndm`. Ein Stab in 2D/3D hat `nst=2`, gelesen würde `statVar[9]`. | Einheitlich 9 Spannungen + Volumen für alle Elemente in 2D/3D |

### 2.6 Mechanik

- **Konforme Übergänge.** Gemeinsame Knoten genügen nur, wenn auch der Flächenansatz gleich ist.
  2D linear (Dreieck, Viereck, Stab) ist immer konform. In 3D ist eine `C3D8`-Fläche bilinear, zwei `C3D4`-Flächen sind
  stückweise linear: die Verschiebung klafft entlang der Diagonale, der Patch-Test mit linearem Feld bleibt aber erfüllt.
  `C3D6` schließt mit seinen Viereckflächen konform an. Alternativ: Tie zwischen getrennten Netzen.
- **Versteifung.** `CPE3` und `C3D4` haben konstante Dehnung: zu steif bei Biegung, Locking für nu gegen 0.5.
- **Stäbe in 2D/3D.** `element_linear_elastic_1d` bricht für `ndm>1` ab. Nötig ist eine neue Routine mit Richtungsvektor.
  Ein Stab hat quer keine Steifigkeit: Knoten, deren Stäbe alle in einer Geraden oder Ebene liegen, machen das System singulär.
  Rundungsfehler verdecken das oft (geprüft); `solve.py` schätzt deshalb die Kondition und gibt eine Warnung aus.
  In 2D (ebener Dehnungszustand, Dicke 1) ist die Stabfläche eine Fläche pro Einheitsdicke.
- **Freiheitsgrade.** Alle Kontinuums- und Stabelemente haben `ndf=ndm`; der globale Wert kann bleiben.
  Balken und Schalen brauchen Rotationen pro Knoten (`dof=(node-1)*ndf+d` steht an vielen Stellen) und wären ein eigenes Vorhaben.

## 3. Umsetzungsschritte

Nach jedem Schritt müssen alle vorhandenen Tests unverändert bestehen.

| Schritt | Inhalt | Punkte | Nachweis |
|---|---|---|---|
| 1 | Umbau ohne neue Funktion: `nen`, `nqp`, `nst`, `Element_type` pro Element; Integration nach Elementform; Index `[q,a]`; `*DLOAD` pro Elset; Ausgabe pro Zelle | A1-A6, B1-B3, C1, E1, E2 | vorhandene Tests und Beispiele mit identischem Ergebnis; neuer Test `*DLOAD` auf Teilbereich |
| 2 | `CPE3`, Mischung mit `CPE4` | Kantentabelle | Patch-Test gemischt; Tie, Kopplung und Kontakt an Dreieckskanten |
| 3 | Stäbe `T2D2`, `T3D2`, Mischung mit Kontinuum | 2.6 | Stab in beliebiger Richtung analytisch; Block mit Stabbewehrung |
| 4 | `C3D4`, `C3D6`, Mischung mit `C3D8` (Volumen) | Ansatz, Integration, Flächentabelle | Patch-Tests gemischt |
| 5 | Dreiecksflächen: Orientierung, Kopplung, Tie | D1-D3 | Patch-Test Tie tri/quad |
| 6 | Dreiecksflächen im Kontakt: erst node-to-surface, dann mortar | D4, D5 | Tangente gegen Differenzenquotient; Kontakt-Patch-Test (mortar) |

Schritt 1 ist Voraussetzung für alles Weitere. Schritte 2, 3 und 4 sind danach voneinander unabhängig;
5 und 6 bauen auf 4 auf. Bis 5 und 6 fertig sind, sollen Dreiecksflächen in 3D mit einer klaren Meldung abgelehnt werden.

## 4. Offene Entscheidungen

1. Welche Elementtypen werden gebraucht? (Vorschlag: zuerst `CPE3` + `CPE4`)
2. Wird Kontakt an 3D-Dreiecksflächen benötigt? (Schritt 6, größter Aufwand)
3. `*DLOAD` nur auf das angegebene Elset ändert Ergebnisse von Eingabedateien, die ein Teil-Elset angeben, sich aber auf die heutige globale Wirkung verlassen.
   (Vorschlag: korrigieren)
