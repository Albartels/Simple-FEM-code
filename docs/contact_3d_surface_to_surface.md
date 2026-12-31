# 3D-Kontakt Surface-to-Surface zwischen deformierbaren Körpern

Theorie und numerische Mechanik als Grundlage für die Implementierung im Simple-FEM-code
(kleine Verzerrungen, Hooke-Material, C3D8-Elemente, Newton-Verfahren, Penalty-Kontakt).

Inhalt

1. Ausgangslage im Code und Ziel
2. Randwertproblem mit Kontakt
3. Kinematik in 3D: Projektion, Normalabstand, Gleitweg
4. Schwache Form und Regularisierung (Penalty, Lagrange, augmentiert)
5. Diskretisierung I: Node-to-Surface (NTS) in 3D
6. Diskretisierung II: Mortar-Methode, echtes Surface-to-Surface
7. Reibung in 3D
8. Algorithmische Aspekte: Suche, Active Set, Newton, Penalty-Wahl
9. Patch-Test und Verifikation
10. Umsetzungsplan für den Simple-FEM-code
11. Literatur

---

## 1. Ausgangslage im Code und Ziel

Was es schon gibt:

| Baustein | Datei | Nutzen für 3D-Kontakt |
|---|---|---|
| NTS-Penalty-Kontakt 2D (konsistente Tangente) | `src_FEM/contact/penalty_contact_nts.py` | Struktur (Suche, Assemblierung, Ausgabe) wird auf 3D übertragen |
| Coulomb-Reibung (Return Mapping, Ankerpunkte als History) | `src_FEM/contact/friction.py` | Algorithmus ist dimensionsunabhängig, Tangentialraum wird 2D |
| Mortar-Tie 3D (Segmentierung, Polygon-Clipping, Integration) | `src_FEM/main/tie_constraint.py` (`project_on_quad`, `clip_polygon`, `mortar_quad`) | Geometrische Kernroutinen für Mortar-Kontakt sind schon da |
| C3D8-Flächen `S1`..`S6` als Element-Surfaces | `read_inp.py` | Slave- und Master-Fläche als `*SURFACE, TYPE=ELEMENT` |

Ziel: Kontakt zwischen zwei deformierbaren 3D-Körpern, bei dem beide Seiten als Flächen
diskretisiert sind (Surface-to-Surface), reibungsfrei und später mit Coulomb-Reibung,
eingebunden in den vorhandenen Newton-Löser (`rsd = fint + fvol + fsur + fcont`, `K = -d rsd/du`).

---

## 2. Randwertproblem mit Kontakt

Zwei Körper $\Omega^{(1)}$ (Slave) und $\Omega^{(2)}$ (Master). Für jeden Körper gelten
Gleichgewicht, Kinematik ($\boldsymbol\varepsilon = \operatorname{sym}\nabla\mathbf u$) und Hooke-Gesetz
($\boldsymbol\sigma = \mathbb C:\boldsymbol\varepsilon$) mit Dirichlet- und Neumann-Rändern.
Zusätzlich gibt es den potentiellen Kontaktrand $\Gamma_c^{(1)}$, $\Gamma_c^{(2)}$.

Die Kontaktspannung auf der Slave-Seite wird zerlegt:

$$
\mathbf t^{(1)} = \boldsymbol\sigma^{(1)}\mathbf n^{(1)} = p_N\,\mathbf n + \mathbf t_T ,
\qquad \mathbf n := \text{äußere Normale der Master-Fläche}
$$

**Normalkontakt (Hertz–Signorini–Moreau / KKT-Bedingungen):**

$$
g_N \ge 0, \qquad p_N \le 0, \qquad p_N\, g_N = 0
$$

Kein Durchdringen, nur Druck, Druck nur bei geschlossenem Spalt. Das ist eine
Ungleichungsnebenbedingung, das Problem ist ein Variationsungleichungsproblem und
damit nichtglatt. Daher braucht man entweder eine Regularisierung (Penalty) oder eine
Active-Set-Strategie (Lagrange-Multiplikatoren).

**Tangentialkontakt (Coulomb):**

$$
\Phi = \|\mathbf t_T\| - \mu |p_N| \le 0, \qquad
\dot{\mathbf g}_T - \dot\gamma\,\frac{\mathbf t_T}{\|\mathbf t_T\|} = \mathbf 0, \qquad
\dot\gamma \ge 0,\; \dot\gamma\,\Phi = 0
$$

Das ist formal identisch mit Plastizität: $\Phi$ ist die Fließfunktion, der Gleitweg
spielt die Rolle der plastischen Dehnung (siehe `friction.py`).

**Kleine Verzerrungen, große Gleitwege?** Der Code arbeitet geometrisch linear für die
Körper, die Kontaktkinematik wird aber in der aktuellen Lage $\mathbf x = \mathbf X + \mathbf u$
ausgewertet (wie im 2D-Kontakt). Damit sind Relativverschiebungen über mehrere Facetten
erlaubt, und die Tangente enthält geometrische Terme aus der Drehung der Master-Fläche.

---

## 3. Kinematik in 3D

### 3.1 Parametrisierung der Master-Fläche

Eine Master-Facette (C3D8-Fläche, bilineares Viereck) mit Knoten $\mathbf x_a$, $a=1..4$:

$$
\mathbf x_m(\xi^1,\xi^2) = \sum_{a=1}^4 N_a(\xi^1,\xi^2)\,\mathbf x_a, \qquad (\xi^1,\xi^2)\in[-1,1]^2
$$

Konvektive Basis, Metrik und Krümmung:

$$
\mathbf a_\alpha = \mathbf x_{m,\alpha}, \qquad
m_{\alpha\beta} = \mathbf a_\alpha\cdot\mathbf a_\beta, \qquad
m^{\alpha\beta} = (m_{\alpha\beta})^{-1}, \qquad
\mathbf n = \frac{\mathbf a_1\times\mathbf a_2}{\|\mathbf a_1\times\mathbf a_2\|}, \qquad
h_{\alpha\beta} = \mathbf x_{m,\alpha\beta}\cdot\mathbf n
$$

Für das bilineare Viereck ist $\mathbf x_{m,11}=\mathbf x_{m,22}=\mathbf 0$, nur
$h_{12}=h_{21}=\tfrac14(\mathbf x_1-\mathbf x_2+\mathbf x_3-\mathbf x_4)\cdot\mathbf n$ ist
ungleich null (verwundene Facette). Bei ebenen Facetten ist $h_{\alpha\beta}=0$.

Mit der Knotenreihenfolge der C3D8-Flächen (`S1`..`S6`) in `read_inp.py` zeigt
$\mathbf a_1\times\mathbf a_2$ in den Körper hinein. Beim Einlesen wird die Reihenfolge
daher pro Facette geprüft (Normale gegen Vektor Elementmittelpunkt → Facettenmittelpunkt)
und bei Bedarf umgedreht, so dass $\mathbf n$ immer aus dem Master-Körper heraus zeigt.

### 3.2 Closest-Point-Projektion

Zu einem Slave-Punkt $\mathbf x_s$ wird der nächste Punkt $\bar{\boldsymbol\xi}$ auf der
Master-Fläche gesucht:

$$
\bar{\boldsymbol\xi} = \arg\min_{\boldsymbol\xi}\|\mathbf x_s - \mathbf x_m(\boldsymbol\xi)\|
\quad\Longleftrightarrow\quad
r_\alpha(\boldsymbol\xi) = \big(\mathbf x_s - \mathbf x_m(\boldsymbol\xi)\big)\cdot\mathbf a_\alpha = 0
$$

Nichtlinear in $\boldsymbol\xi$, gelöst mit lokalem Newton (das macht `project_on_quad`
bereits):

$$
A_{\alpha\beta}\,\Delta\xi^\beta = r_\alpha, \qquad
A_{\alpha\beta} = m_{\alpha\beta} - g_N\,h_{\alpha\beta}
$$

Gültig, wenn $\bar\xi^\alpha\in[-1,1]$ (mit kleiner Toleranz an den Kanten).

### 3.3 Normalabstand (Gap)

$$
g_N = \big(\mathbf x_s - \mathbf x_m(\bar{\boldsymbol\xi})\big)\cdot\bar{\mathbf n}
$$

$g_N<0$ bedeutet Durchdringung. Vorzeichenkonvention wie im 2D-Code.

### 3.4 Tangentialer Gleitweg

Die Relativbewegung in Tangentialrichtung wird über die Änderung der konvektiven
Koordinaten gemessen:

$$
\dot{\mathbf g}_T = \dot{\bar\xi}^\alpha\,\mathbf a_\alpha ,
\qquad
\|\dot{\mathbf g}_T\| = \sqrt{m_{\alpha\beta}\,\dot{\bar\xi}^\alpha\dot{\bar\xi}^\beta}
$$

(objektives Maß: der Slave-Punkt wandert relativ zum Material der Master-Fläche).

Praktisch (wie im 2D-Code): jeder haftende Slave-Punkt hat einen Ankerpunkt
$\boldsymbol\xi_0$ auf der Master-Fläche (History-Variable). Der tangentiale Gap ist

$$
g_{T\alpha} = \big(\mathbf x_s - \mathbf x_m(\boldsymbol\xi_0)\big)\cdot\mathbf a_\alpha ,
\qquad
\mathbf g_T = g_{T\alpha}\,\mathbf a^\alpha, \quad \mathbf a^\alpha = m^{\alpha\beta}\mathbf a_\beta
$$

---

## 4. Schwache Form und Regularisierung

Prinzip der virtuellen Arbeit für beide Körper plus Kontaktbeitrag (auf der Slave-Seite
integriert):

$$
\sum_{i=1}^2\left[\int_{\Omega^{(i)}}\boldsymbol\sigma:\delta\boldsymbol\varepsilon\,dV
- \int_{\Omega^{(i)}}\mathbf b\cdot\delta\mathbf u\,dV
- \int_{\Gamma_\sigma^{(i)}}\bar{\mathbf t}\cdot\delta\mathbf u\,dA\right]
+ \underbrace{\int_{\Gamma_c^{(1)}}\big(-p_N\,\delta g_N - \mathbf t_T\cdot\delta\mathbf g_T\big)\,dA}_{\delta W_c}
= 0
$$

(Vorzeichen von $p_N$ so, dass $p_N\le0$ Druck ist; $-p_N\,\delta g_N$ ist die Arbeit des
Kontaktdrucks am virtuellen Spalt.)

Drei Möglichkeiten, die KKT-Bedingungen zu erfüllen:

| Verfahren | Kontaktdruck | Vorteile | Nachteile |
|---|---|---|---|
| **Penalty** | $p_N = \varepsilon_N\langle -g_N\rangle$ | keine Zusatzunbekannten, passt direkt zum vorhandenen Löser | Durchdringung $\sim 1/\varepsilon_N$, Konditionierung bei großem $\varepsilon_N$ |
| **Lagrange-Multiplikatoren** | $p_N = \lambda_N$ (Unbekannte) | Bedingung exakt | Sattelpunktproblem, Active Set nötig; mit dualen Mortar-Ansätzen kondensierbar |
| **Augmentiert Lagrange** (Uzawa) | $p_N = \langle\lambda_N + \varepsilon_N(-g_N)\rangle$ | exakt nach Uzawa-Schleife, moderates $\varepsilon_N$ | äußere Schleife, langsamere Konvergenz |

Für den Simple-FEM-code: **Penalty** (wie 2D), mit späterer Option einer
Augmented-Lagrange-Schleife um den Newton-Löser (gering invasiv: $\lambda$ pro Slave-Knoten
als History, Update nach Konvergenz).

Penalty-Potential (reibungsfrei):

$$
\Pi_c = \frac{\varepsilon_N}{2}\int_{\Gamma_c^{(1)}}\langle -g_N\rangle^2\,dA,
\qquad
\delta\Pi_c = -\int \varepsilon_N\langle -g_N\rangle\,\delta g_N\,dA,
\qquad
\Delta\delta\Pi_c = \int \varepsilon_N H(-g_N)\big(\Delta g_N\,\delta g_N + g_N\,\Delta\delta g_N\big)\,dA
$$

Der zweite Term $g_N\,\Delta\delta g_N$ ist der geometrische Anteil
(Drehung der Normalen, Wandern des Projektionspunkts). Er ist für quadratische
Konvergenz nötig; bei kleinen Durchdringungen klein, aber nicht vernachlässigbar, sobald
gleitet.

---

## 5. Diskretisierung I: Node-to-Surface (NTS) in 3D

Der direkte Schritt vom vorhandenen 2D-Code: das Integral wird durch eine Summe über
Slave-Knoten ersetzt (Kollokation), $\int(\cdot)\,dA \approx \sum_s A_s(\cdot)_s$ bzw. ohne
Flächengewicht wie im 2D-Code.

Kontaktelement: Slave-Knoten $s$ + 4 Master-Knoten, $3\cdot5 = 15$ Freiheitsgrade,
$\delta\mathbf u_c = [\delta\mathbf u_s,\delta\mathbf u_1,\ldots,\delta\mathbf u_4]$.

### 5.1 Variation

$$
\delta g_N = \big(\delta\mathbf u_s - \sum_a N_a(\bar{\boldsymbol\xi})\,\delta\mathbf u_a\big)\cdot\mathbf n
= \mathbf N\cdot\delta\mathbf u_c ,
\qquad
\mathbf N = [\,\mathbf n,\;-N_1\mathbf n,\;\ldots,\;-N_4\mathbf n\,]
$$

($\delta\bar\xi$ und $\delta\mathbf n$ fallen heraus, weil $\mathbf a_\alpha\perp\mathbf n$
und $\delta\mathbf n\perp\mathbf n$.)

### 5.2 Hilfsvektoren

$$
\mathbf T_\alpha = [\,\mathbf a_\alpha,\;-N_1\mathbf a_\alpha,\;\ldots,\;-N_4\mathbf a_\alpha\,],
\qquad
\mathbf N_\alpha = [\,\mathbf 0,\;N_{1,\alpha}\mathbf n,\;\ldots,\;N_{4,\alpha}\mathbf n\,]
$$

d.h. $\mathbf T_\alpha\cdot\delta\mathbf u_c = (\delta\mathbf x_s-\delta\mathbf x_m)\cdot\mathbf a_\alpha$
und $\mathbf N_\alpha\cdot\delta\mathbf u_c = \mathbf n\cdot\delta\mathbf x_{m,\alpha}$.

Variation des Projektionspunkts (aus Linearisierung von $r_\alpha=0$):

$$
\delta\bar\xi^\alpha = \mathbf D^\alpha\cdot\delta\mathbf u_c,
\qquad
\mathbf D^\alpha = (A^{-1})^{\alpha\beta}\big(\mathbf T_\beta + g_N\,\mathbf N_\beta\big)
$$

### 5.3 Linearisierung von $\delta g_N$

$$
\Delta\delta g_N =
-\big(\delta^\alpha_\gamma - g_N\,m^{\alpha\beta}h_{\beta\gamma}\big)
\big(\mathbf N_\alpha\otimes\mathbf D^\gamma + \mathbf D^\gamma\otimes\mathbf N_\alpha\big)
-\big(h_{\alpha\gamma} - g_N\,h_{\alpha\beta}m^{\beta\delta}h_{\delta\gamma}\big)\,\mathbf D^\alpha\otimes\mathbf D^\gamma
+ g_N\,m^{\alpha\gamma}\,\mathbf N_\alpha\otimes\mathbf N_\gamma
$$

(Summation über doppelte griechische Indizes, $\alpha,\beta,\gamma,\delta\in\{1,2\}$.)
Die Formel ist symmetrisch und wurde gegen eine Finite-Differenzen-Hessematrix von $g_N$
für ein verwundenes bilineares Viereck geprüft (Abweichung $\approx 10^{-8}$, also FD-Fehler).

Kontrolle: Für die 2D-Gerade ($h=0$, $m=l^2$, ein Index) ergibt sich exakt
$\Delta\delta g_N = -\tfrac1l(\mathbf T\otimes\mathbf N_0 + \mathbf N_0\otimes\mathbf T) - \tfrac{g}{l^2}\mathbf N_0\otimes\mathbf N_0$,
die Formel aus `penalty_contact_nts.py`.

### 5.4 Residuum und Tangente des Kontaktelements

$$
\mathbf f_c = -\varepsilon_N\,g_N\,\mathbf N,
\qquad
\mathbf K_c = \varepsilon_N\big(\mathbf N\otimes\mathbf N + g_N\,\Delta\delta g_N\big)
\qquad (g_N<0)
$$

### 5.5 Warum NTS allein nicht reicht

- **Kontakt-Patch-Test:** Eine konstante Druckspannung wird über nicht-konforme Netze mit
  NTS (one-pass) nicht exakt übertragen; Fehler bleiben bei Netzverfeinerung bestehen.
- **Two-pass** (jeder Körper einmal Slave) besteht den Patch-Test, sperrt aber
  (Überbestimmtheit, LBB verletzt), siehe Warnung im README.
- **Nichtglattheit:** An Kanten/Ecken zwischen Master-Facetten springt $\mathbf n$; ein
  Slave-Knoten kann zwischen Facetten wechseln oder keine gültige Projektion haben
  (konvexe Kante: "Projektionsloch", konkave Kante: zwei Projektionen). Das stört die
  Newton-Konvergenz.

NTS 3D ist dennoch ein wertvoller erster Schritt: einfach, robust für viele Fälle, und
alle Kinematikroutinen werden für Mortar wiederverwendet.

---

## 6. Diskretisierung II: Mortar-Methode (Surface-to-Surface)

Idee: die Kontaktbedingung wird nicht punktweise, sondern **schwach (integral)** über die
Slave-Fläche gefordert. Das ist dasselbe Prinzip wie im vorhandenen Mortar-Tie
($D\,\mathbf u_s = M\,\mathbf u_m$), nur mit einer Ungleichung statt einer Gleichung.

### 6.1 Diskrete Kontaktspannung und gewichteter Gap

Der Kontaktdruck wird auf der Slave-Fläche interpoliert:

$$
p_N^h = \sum_j \Phi_j\,p_j
$$

mit Standard-Ansätzen $\Phi_j = N^s_j$ oder **dualen Ansätzen** (biorthogonal:
$\int\Phi_j N^s_k\,dA = \delta_{jk}\int N^s_k\,dA$, ergibt diagonales $D$).

Gewichteter Spalt pro Slave-Knoten $j$:

$$
\tilde g_j = \int_{\Gamma_c^{(1),h}} \Phi_j\, g_N\, dA
\;\approx\; \int \Phi_j\,\mathbf n_j\cdot\Big(\sum_k N^s_k\mathbf x_k - \sum_l N^m_l(\hat{\boldsymbol\xi})\,\mathbf x_l\Big)\,dA
$$

In Matrixform (ähnlich zum Tie): $\tilde g_j = \mathbf n_j\cdot\big(\sum_k D_{jk}\mathbf x_k - \sum_l M_{jl}\mathbf x_l\big)$ mit

$$
D_{jk} = \int \Phi_j N^s_k\,dA, \qquad M_{jl} = \int \Phi_j N^m_l\,dA
$$

Die KKT-Bedingungen gelten dann **knotenweise für die gewichteten Größen**:
$\tilde g_j\ge0,\; p_j\le0,\; p_j\tilde g_j = 0$.

### 6.2 Normalen

Für Mortar werden **gemittelte Knotennormalen** $\mathbf n_j$ auf der Slave-Seite verwendet
(Mittel der Facettennormalen der angrenzenden Slave-Flächen, normiert). Dadurch ist das
Normalenfeld stetig, Kanten- und Eckprobleme von NTS verschwinden weitgehend. Projektion
erfolgt entlang $\mathbf n_j$ (bzw. des interpolierten Normalenfelds) vom Slave auf den
Master.

### 6.3 Segmentierung und Integration (3D)

Das Integral muss über Teilflächen ausgewertet werden, auf denen die Integranden glatt
sind (sonst kein exakter Patch-Test). Für jedes Paar Slave-Facette / Master-Facette
(nach grober Suche):

1. **Hilfsebene:** Ebene durch den Slave-Facettenmittelpunkt mit dessen Normale.
2. **Projektion** aller 4 Slave- und 4 Master-Knoten in diese Ebene.
3. **Polygon-Clipping** (Sutherland–Hodgman, beide Vierecke konvex) liefert das
   Überlappungspolygon (`clip_polygon` im Tie-Code).
4. **Triangulierung** des Polygons (Mittelpunkt-Fächer).
5. **Gauß-Integration** auf jedem Dreieck (z.B. 7-Punkt-Regel, schon vorhanden): Für jeden
   Integrationspunkt Rückprojektion auf Slave- und Master-Facette
   $\Rightarrow \boldsymbol\xi^s,\boldsymbol\xi^m$, Auswertung von $\Phi_j$, $N^s_k$, $N^m_l$,
   $g_N$.

Damit werden $D$, $M$ und $\tilde g_j$ assembliert. Das ist exakt der Ablauf von
`mortar_quad`, ergänzt um $g_N$ im Integranden und die Normalen.

### 6.4 Penalty-Mortar (Vorschlag für den Code)

Penalty auf dem gewichteten Gap, skaliert mit der Knotenfläche $A_j = \int\Phi_j\,dA$
(damit $\varepsilon_N$ die Einheit Druck/Länge behält):

$$
p_j = \varepsilon_N\,\frac{\langle -\tilde g_j\rangle}{A_j},
\qquad
\Pi_c = \sum_j \frac{\varepsilon_N}{2A_j}\langle -\tilde g_j\rangle^2
$$

$$
\mathbf f_c = -\sum_j p_j\,\frac{\partial\tilde g_j}{\partial\mathbf u},
\qquad
\mathbf K_c = \sum_{j\,\text{aktiv}} \frac{\varepsilon_N}{A_j}
\Big(\frac{\partial\tilde g_j}{\partial\mathbf u}\otimes\frac{\partial\tilde g_j}{\partial\mathbf u}
+ \tilde g_j\,\frac{\partial^2\tilde g_j}{\partial\mathbf u^2}\Big)
$$

Die Kraft auf Slave-Knoten $k$ und Master-Knoten $l$ ist dann (in erster Näherung, ohne
Variation der Normalen und Segmente):

$$
\mathbf f_k = -\sum_j p_j D_{jk}\,\mathbf n_j, \qquad \mathbf f_l = +\sum_j p_j M_{jl}\,\mathbf n_j
$$

Das ist das kontaktmechanische Analogon zu $\mathbf T^T\mathbf r$ beim Tie: der Master
erhält die Kräfte über $M$ und ist damit im Gleichgewicht mit dem Slave
($\sum_k D_{jk} = \sum_l M_{jl}$ bei vollständiger Überdeckung).

### 6.5 Linearisierung

$\tilde g_j$ hängt von $\mathbf u$ ab über: Knotenlagen, Slave-Normalen $\mathbf n_j$,
Projektionspunkte $\boldsymbol\xi^s,\boldsymbol\xi^m$ und die **Segmentgrenzen**
(Clip-Polygon-Ecken). Die vollständige Linearisierung (Popp et al. 2010) ist umfangreich.
Optionen, nach Aufwand sortiert:

| Option | Aufwand | Konvergenz |
|---|---|---|
| a) nur $D$, $M$, $\mathbf n_j$ eingefroren, $\partial\tilde g_j/\partial\mathbf u$ aus $D$/$M$ | gering | linear bis superlinear, robust bei kleinen Gleitwegen |
| b) + Variation der Normalen und Projektionspunkte, Segmentgrenzen eingefroren | mittel | fast quadratisch |
| c) vollständig, inkl. Segmentierung | hoch | quadratisch |
| d) **Complex-Step-Differentiation** der Kontaktkraft pro Facettenpaar | gering (numpy kann komplex rechnen, Vergleiche im Clipping nutzen den Realteil) | quadratisch bis auf Maschinengenauigkeit, teurer |

Empfehlung: zuerst (a) zum Aufbau und Patch-Test, dann (d) als exakte Referenz bzw. als
Tangente für die kleinen Beispiele des Codes, ggf. später (b)/(c) analytisch.

### 6.6 Eigenschaften

- Besteht den **Kontakt-Patch-Test** für nicht-konforme Netze (one-pass, kein Sperren).
- Optimale Konvergenzraten (Mortar ist eine variational konsistente Kopplung, inf-sup-stabil
  für lineare Elemente).
- Glattere Kontaktkräfte, kaum Abhängigkeit von der Wahl Slave/Master (feineres Netz als
  Slave wählen; beim Tie umgekehrt als in Abaqus, weil hier der Slave die Integrationsseite
  ist).

---

## 7. Reibung in 3D

Algorithmus wie in `friction.py`, nur mit 2D-Tangentialraum (Return Mapping wie
J2-Plastizität mit radialem Rückprojizieren in der Tangentialebene):

1. Trial: $\mathbf t_T^{tr} = \varepsilon_T\,\mathbf g_T$ (Gap zum Ankerpunkt $\boldsymbol\xi_0$, Abschnitt 3.4).
2. $\Phi^{tr} = \|\mathbf t_T^{tr}\| - \mu\,p$ mit $p=\varepsilon_N\langle-g_N\rangle$.
3. Haften ($\Phi^{tr}\le0$): $\mathbf t_T = \mathbf t_T^{tr}$, Tangente $\varepsilon_T(\ldots)$.
4. Gleiten: $\mathbf t_T = \mu p\,\mathbf s$, $\mathbf s = \mathbf t_T^{tr}/\|\mathbf t_T^{tr}\|$; Ankerpunkt
   so verschieben, dass $\varepsilon_T\mathbf g_T = \mathbf t_T$.
   Tangente nicht-symmetrisch:
   $\mu\varepsilon_N\,\mathbf s\otimes\mathbf N + \mu p\,\varepsilon_T/\|\mathbf t^{tr}\|\,(\mathbf 1 - \mathbf s\otimes\mathbf s)(\ldots)$.

Neu gegenüber 2D: In 3D ist $\mathbf s$ ein Vektor in der Tangentialebene, die Gleitrichtung
kann sich drehen. Der Term $(\mathbf 1-\mathbf s\otimes\mathbf s)/\|\mathbf t^{tr}\|$ ist die
"Plastizitäts-Tangente" für die Richtungsänderung. Die Stabilisierungen aus dem 2D-Code
(Slip-Tangente nur bei gleicher Gleitrichtung wie in der Voriteration, Schrittweitenbegrenzung)
übertragen sich mit $\mathbf s_{prev}\cdot\mathbf s > 0$ als Kriterium.

Bei Mortar: Ankerpunkte bzw. gewichtete Gleitwege
$\tilde{\mathbf g}_{T,j} = \int\Phi_j\,\dot{\mathbf g}_T\,dA$ pro Slave-Knoten (objektive
Formulierung nach Gitterle/Popp). Für den Code: zuerst Reibung nur für NTS 3D.

---

## 8. Algorithmische Aspekte

**Suche.**
- Grob (global): Bounding Box jeder Master-Facette, um $\delta$ (z.B. halbe typische
  Facettengröße) aufgeweitet; Slave-Punkt bzw. Slave-Facette nur gegen überlappende Boxen
  testen. Für kleine Modelle genügt Brute Force wie in 2D; für größere: Bucket-Sort/Grid.
- Fein (lokal): Closest-Point-Projektion, Gültigkeit $\xi^\alpha\in[-1-\text{tol},1+\text{tol}]$.
- Mehrdeutigkeiten: kleinstes $|g_N|$ wählen (wie 2D), bei Kanten die Facette, deren
  Projektion innerhalb liegt; ohne gültige Projektion (konvexe Kante) Projektion auf die
  nächste Kante/Ecke als Fallback (NTS).

**Active Set.** Penalty: aktiv, wenn $g_N<0$ (bzw. $\tilde g_j<0$). Die Menge darf sich
innerhalb des Newton-Verfahrens ändern; bei Oszillationen (Knoten springt zwischen
offen/geschlossen) hilft eine Begrenzung, die Menge nach $k$ Iterationen einzufrieren und
nach Konvergenz zu prüfen.

**Newton.** Kontakt ist nur stückweise glatt (Knick bei $g_N=0$, Facettenwechsel). Gute
Inkrementgröße über `*STATIC` ist der wichtigste Stabilisator. Linesearch ist optional.

**Wahl des Penalty-Parameters.** Richtwert $\varepsilon_N \approx c\,E/h$ mit
$h$ = Elementgröße, $c\in[10,1000]$. Durchdringung $\approx p/\varepsilon_N$; zu groß
verschlechtert die Kondition von $\mathbf K$. Bei NTS ohne Flächengewicht hat $\varepsilon_N$
die Einheit Kraft/Länge (wie bisher), bei Mortar Druck/Länge. Diese Einheitenfrage muss im
Input klar dokumentiert werden.

**Kleine Verzerrungen.** Die Körper sind linear, die Kontaktgeometrie wird in der aktuellen
Lage ausgewertet: das Gesamtproblem ist nichtlinear, Newton bleibt nötig. Große Rotationen
der Körper sind trotzdem nicht korrekt abgebildet (lineare Kinematik im Kontinuum).

---

## 9. Patch-Test und Verifikation

Geplante Tests (analog zu `tests/`):

1. **Kontakt-Patch-Test 3D:** zwei Quader, nicht-konforme Netze in der Kontaktfläche
   (z.B. 3×3 auf 4×4), gleichmäßiger Druck $\bar p$ oben, Lagerung unten. Erwartung:
   homogener Spannungszustand $\sigma_{zz}=-\bar p$ in beiden Körpern.
   NTS: kleiner, netzabhängiger Fehler; Mortar: exakt (bis auf Penalty-Durchdringung).
2. **Konsistenz der Tangente:** Vergleich $\mathbf K_c$ mit Finite-Differenzen der
   Kontaktkraft für ein einzelnes Kontaktelement (verwundene Facette, gleitend).
3. **Quadratische Konvergenz** des Newton-Residuums bei festem Active Set.
4. **Hertz-Kontakt** (Kugel bzw. Zylinder auf Block) als qualitativer Vergleich der
   Druckverteilung, mit grobem Netz nur Tendenz.
5. **Reibung:** Block auf Block, Normalkraft und Tangentialschub; Haften bis $\mu N$,
   danach Gleiten, Reaktionskraft $= \mu N$.

---

## 10. Umsetzungsplan für den Simple-FEM-code

Stufe 1: NTS 3D, reibungsfrei (Penalty) — **umgesetzt**
- `src_FEM/contact/penalty_contact_nts3d.py`: `project_on_face`, `nts3d_kinematics`
  (Projektion, $\mathbf a_\alpha$, $m$, $h$, $\mathbf n$, $g_N$), `nts3d_element`
  (15×15 nach 5.4), `contact_nts3d` (Suche mit Bounding-Box-Filter, Assemblierung);
  `contact_nts` verzweigt für `ndm=3` dorthin.
- Master: `*SURFACE, TYPE=ELEMENT` mit C3D8-Flächen `S1`..`S6`; Slave: Knotenflächen oder
  Element-Surfaces (Knoten daraus, gilt auch in 2D).
- Rand der Master-Fläche: Slave-Knoten genau über der Außenkante verlieren sonst durch
  Rundung die Projektion, der Slave-Körper wird unterbestimmt. Daher werden Facetten mit
  Projektion im Inneren bevorzugt, und nur wenn keine existiert, wird eine um 2 % (in
  $\xi$) erweiterte Facette akzeptiert.
- Ein Spalt von exakt 0 ist nicht aktiv: bei Lastvorgabe braucht der Slave-Körper im
  ersten Schritt eine Lagerung (kleine Anfangsüberlappung oder Verschiebungsvorgabe).
- Reibung in 3D ergibt eine Fehlermeldung (Stufe 3).
- Tests (`tests/test_contact_nts3d.py`): Projektion, Kraft = Gradient des Potentials,
  Tangente gegen FD (verwundene Facette), 2D-Grenzfall = `nts_element`, homogene Lösung
  bei konformen Netzen, Gleichgewicht und quadratische Konvergenz bei nicht-konformen
  Netzen, Face-Orientierung, Beispiel `examples/contact_nts_3d.inp`.

Stufe 2: Mortar-Kontakt 3D (Penalty, reibungsfrei) = eigentliches Surface-to-Surface — **umgesetzt**
- `src_FEM/contact/penalty_contact_mortar3d.py`, Input
  `*CONTACT PAIR, PENALTY=eps, TYPE=SURFACE TO SURFACE` (Slave und Master:
  Element-Surfaces, Default bleibt NTS wie in Abaqus).
- Formulierung wie 6.1/6.4: gewichteter Spalt $\tilde g_j = \mathbf n_j\cdot\mathbf d_j$,
  $\mathbf d_j = \sum_l M_{jl}\mathbf x_l - \sum_k D_{jk}\mathbf x_k$, Standard-Ansätze als
  Gewichte, $A_j=\sum_k D_{jk}$, $p_j = \varepsilon\langle-\tilde g_j\rangle/A_j$.
  Residuum = Mortar-Kraft $\mathbf f = [-D,\;M]^T\mathbf z$, $\mathbf z_j = p_j\mathbf n_j$
  (wie bei Lagrange-Multiplikatoren, nicht der Gradient von $\Pi_c$).
- Segmentierung: Hilfsebene der Slave-Facette, Sutherland–Hodgman-Clipping,
  Fächertriangulierung, 7-Punkt-Regel; Projektion der Integrationspunkte entlang der
  Normalen der Hilfsebene auf Slave- und Master-Facette.
- Tangente: vollständig (Variante d aus 6.5). $\partial D$, $\partial M$ pro Facettenpaar
  per Complex Step über alle 24 Koordinaten gleichzeitig (Batch-Dimension, Entscheidungen
  des Clippings auf dem Realteil); $\partial\mathbf n_j$ ebenso; Rest analytisch
  (Kettenregel). Ergebnis nicht-symmetrisch, quadratische Konvergenz.
- Tests (`tests/test_contact_mortar3d.py`): D = M = Massenmatrix bei deckungsgleichen
  Facetten, Partition der Slave-Facette ($\sum_l M_{jl} = A_j$), Complex-Step gegen FD,
  Gesamttangente gegen FD (verdrehte, verrauschte Netze), Kontakt-Patch-Test
  nicht-konform: Mortar exakt (Fehler ~1e-15), NTS mit gleicher Penalty mehrere Prozent
  Fehler; Beispiel `examples/contact_mortar_3d.inp`.
- Offene Punkte: Kosten (Assemblierung ~2× NTS durch Complex Step), duale Ansätze,
  Kanten der Slave-Fläche ohne Master-Überdeckung werden nur anteilig gewichtet
  (korrekt, aber $A_j$ klein), Suche über Bounding Boxes (brute force).

Stufe 3: Reibung
- NTS 3D — **umgesetzt** (`nts3d_friction` in `penalty_contact_nts3d.py`):
  Ankerpunkt $\boldsymbol\xi_0$ (konvektive Koordinaten auf der Master-Facette) als
  History, tangentialer Spalt als Vektor
  $\mathbf g_T = (\mathbf 1-\mathbf n\otimes\mathbf n)(\mathbf x_s-\mathbf x_m(\boldsymbol\xi_0))$
  mit der Normalen am aktuellen Projektionspunkt; Gradient $\mathbf G$ analytisch
  (inkl. Drehung von $\mathbf n$ und Wandern des Projektionspunkts), Term
  $\mathbf t\cdot\partial\mathbf G$ per Complex Step; Return Mapping radial in der
  Tangentialebene; neuer Ankerpunkt nach Gleiten aus
  $\varepsilon_T\mathbf g_T(\boldsymbol\xi_0) = \mathbf t$ (lokaler Newton). Facettenwechsel:
  materieller Ankerpunkt wird auf die neue Facette projiziert. Stabilisierung wie 2D
  (Haft-Tangente bis zur bestätigten Gleitrichtung $\mathbf e\cdot\mathbf e_{prev}>0$,
  Schrittweitenbegrenzung).
- Erfahrung: Unter Lastvorgabe mit großen Inkrementen schert der Haft-Prädiktor flache
  Blöcke so stark, dass Knoten abheben; kleinere Inkremente (z.B. 10) lösen das.
- Tests: $\mathbf G$ gegen FD, Haft- und Gleit-Tangente gegen FD, Ankerpunkt nach
  Return Mapping, volles Gleiten ($|\mathbf t| = \mu p$ an jedem Knoten, Resultierende in
  Bewegungsrichtung), Haften, Beispiel `examples/contact_friction_3d.inp`.
- Mortar — **umgesetzt** (`mortar_friction` in `penalty_contact_mortar3d.py`):
  objektiver gewichteter Gleitweg pro Slave-Knoten (Gitterle et al. 2010)
  $\tilde{\mathbf u}_j = \sum_l (M_{jl}-M^n_{jl})\mathbf x_l - \sum_k (D_{jk}-D^n_{jk})\mathbf x_k$
  ($D^n$, $M^n$: Zeilen des letzten konvergierten Inkrements bzw. bei neuem Kontakt des
  Inkrementanfangs, ausgewertet mit den aktuellen Lagen: Gleiten relativ zu den
  materiellen Punkten des Masters; Starrkörperbewegungen erzeugen keinen Gleitweg).
  History: tangentiale Spannung $\mathbf t^n_j$ und die Zeilen $D^n$, $M^n$.
  Versuchsspannung
  $\mathbf t_{tr} = (\mathbf 1-\mathbf n_j\otimes\mathbf n_j)(\mathbf t^n_j + \varepsilon_T\tilde{\mathbf u}_j/A_j)$,
  Return Mapping wie oben; der Spannungsvektor $\mathbf z_j = p_j\mathbf n_j + \mathbf t_j$
  wird über $D$, $M$ verteilt. Tangente konsistent (Ableitungen von $D$, $M$, $\mathbf n_j$,
  $A_j$ wie im reibungsfreien Fall).
- Tests: Tangente gegen FD (Haften, Gleiten), volles Gleiten ($|\mathbf t_j| = \mu p_j$,
  Resultierende $\mu F_N$ in Bewegungsrichtung), Haften; Beispiel
  `examples/contact_mortar_friction_3d.inp` (Laufzeit ~2 min, nur Einlesen im Test).
- Beobachtung: schon die Normalbelastung erzeugt wegen unterschiedlicher Querdehnung der
  Körper Tangentialspannungen; bei $\mu=0.5$ gleiten die Randknoten (Teilgleiten).
- Offen: Laufzeit (Complex-Step pro Facettenpaar, Python-Schleifen).

Stufe 4 (optional): Augmented Lagrange (Uzawa) um den Newton-Löser für genaue
Kontaktbedingung ohne großes $\varepsilon_N$.

Ausgabe: Gap, Kontaktdruck und Zustand (open/stick/slip) pro Slave-Knoten ins Terminal und
`.vtu` (`F_contact`, zusätzlich `p_contact`).

---

## 11. Literatur

- P. Wriggers: *Computational Contact Mechanics*, 2. Aufl., Springer 2006 (Kinematik,
  NTS 3D, Linearisierung, Reibung).
- T.A. Laursen: *Computational Contact and Impact Mechanics*, Springer 2002 (Mortar,
  Variationsungleichungen).
- M.A. Puso, T.A. Laursen: A mortar segment-to-segment contact method for large
  deformation solid mechanics, CMAME 193 (2004).
- A. Popp, M.W. Gee, W.A. Wall: A finite deformation mortar contact formulation using a
  primal–dual active set strategy, IJNME 79 (2009); A. Popp et al., 3D-Variante, IJNME 83 (2010).
- B.I. Wohlmuth: Variationally consistent discretization schemes and numerical algorithms
  for contact problems, Acta Numerica 20 (2011) (duale Mortar-Ansätze).
- J.C. Simo, T.A. Laursen: An augmented Lagrangian treatment of contact problems involving
  friction, Computers & Structures 42 (1992).
