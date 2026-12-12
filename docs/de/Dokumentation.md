# Simple-FEM-code – Theorie- und Code-Dokumentation

Diese Dokumentation beschreibt die mechanischen Grundgleichungen, ihre
Finite-Elemente-Diskretisierung und die Stellen im Code, an denen die
einzelnen Gleichungen umgesetzt sind. Sie ist in drei Teile gegliedert:

1. [Kontinuumsmechanik mit Kontakt](#1-kontinuumsmechanik-mit-kontakt)
2. [FE-Diskretisierung und Assemblierung](#2-fe-diskretisierung-und-assemblierung)
3. [Positionen im Code](#3-positionen-im-code)

Die Formeln sind in LaTeX-Notation geschrieben (GitHub rendert sie direkt).
Zeilenangaben beziehen sich auf den Stand dieses Commits.

---

## Notation

| Symbol | Bedeutung | Name im Code |
|---|---|---|
| $\mathbf X$, $\mathbf x = \mathbf X + \mathbf u$ | Referenz- bzw. Momentankoordinate | `X1`, `Xe`, `x` |
| $\mathbf u$ | Verschiebung | `u[:,0]` (aktuell), `u[:,1]` (letztes konvergiertes Inkrement) |
| $\boldsymbol\varepsilon$, $\boldsymbol\sigma$ | Verzerrungs- und Spannungstensor | `eps`, `sig` |
| $\mathbb C$ | Elastizitätstensor 4. Stufe | `EE` |
| $\lambda,\ \mu$ | Lamé-Konstanten | `lambda1`, `mu1` |
| $N_A$, $\nabla N_A$ | Ansatzfunktion des Knotens $A$ und ihr Gradient | `shp`, `G` |
| $\xi$ | lokale (isoparametrische bzw. konvektive) Koordinate | `q`, `xi` |
| $\mathbf J$ | Jacobi-Matrix $\partial\mathbf X/\partial\boldsymbol\xi$ | `Jac` |
| $g_N$, $g_T$ | Normal- bzw. Tangentialklaffung (gap) | `g`, `gN`, `gT` |
| $\mathbf n$, $\mathbf a$ | Normalen- bzw. Tangenteneinheitsvektor der Master-Fläche | `n`, `a` |
| $\epsilon_N$, $\epsilon_T$ | Penalty-Parameter normal / tangential | `eps`/`contact.penalty`, `eps_T` |
| $\mu_f$ | Coulomb-Reibkoeffizient | `contact.mu` |
| $\mathbf R$ | Residuum (Ungleichgewichtskraft) | `rsd` |
| $\mathbf K = -\partial\mathbf R/\partial\mathbf u$ | Tangentensteifigkeit | `K` |
| $\mathbf T$ | Transformationsmatrix der Zwangsbedingungen $\mathbf u = \mathbf T\,\mathbf u_I$ | `tie.T`, `tie.TF` |
| `ndm`, `ndf`, `nen`, `nqp`, `nnp`, `nel`, `nst` | Raumdimension, Freiheitsgrade/Knoten, Knoten/Element, Gaußpunkte/Element, Knotenanzahl, Elementanzahl, Zustandsvariablen/Element | |

Indexkonvention: $A,B$ Knotenindizes, $i,j,k,l$ Raumrichtungen; über doppelt
auftretende Raumindizes wird summiert.

---

## 1. Kontinuumsmechanik mit Kontakt

### 1.1 Kinematik (geometrisch lineare Theorie)

Der Code arbeitet in der Theorie kleiner Verzerrungen. Der linearisierte
Verzerrungstensor ist der symmetrische Anteil des Verschiebungsgradienten:

```math
\boldsymbol\varepsilon = \operatorname{sym}(\nabla\mathbf u)
= \tfrac12\left(\nabla\mathbf u + \nabla\mathbf u^{T}\right),
\qquad
\varepsilon_{ij} = \tfrac12\left(u_{i,j}+u_{j,i}\right).
```

Spezialfälle:

* **Ebener Verzerrungszustand (2D, CPE4):** $\varepsilon_{i3}=0$. Intern wird
  immer mit $3\times3$-Tensoren gerechnet (`tdm=3`), die Komponenten außerhalb
  der Ebene bleiben null. Die Spannung $\sigma_{33}=\lambda\,\mathrm{tr}\,\boldsymbol\varepsilon$
  entsteht automatisch und wird mit ausgegeben.
* **Stab (1D, T1D2):** $\varepsilon = \mathrm du/\mathrm dX$.

**Ausnahme Kontakt:** Die Kontaktkinematik (Klaffung, Normale, Projektion)
wird in der *Momentankonfiguration* $\mathbf x = \mathbf X + \mathbf u$
ausgewertet. Das Gesamtproblem ist dadurch – auch bei linear-elastischem
Material – nichtlinear (Kontaktstatus, Rotation der Master-Segmente,
Reibung), und es wird mit dem Newton-Verfahren gelöst.

### 1.2 Gleichgewicht und Randbedingungen (starke Form)

Gesucht ist $\mathbf u$ im Gebiet $\Omega$ mit

```math
\operatorname{div}\boldsymbol\sigma + \mathbf b = \mathbf 0 \quad\text{in } \Omega,
\qquad
\mathbf u = \bar{\mathbf u}\ \text{auf } \Gamma_u,
\qquad
\boldsymbol\sigma\,\mathbf n = \bar{\mathbf t}\ \text{auf } \Gamma_t,
```

zuzüglich der Kontaktbedingungen auf $\Gamma_c$ (Abschnitt 1.4) und der
Zwangsbedingungen (Abschnitt 1.6). Statik, keine Trägheit: der dynamische
Kraftvektor `fdyn` ist im Code vorgesehen, aber identisch null.

Die Belastung ist quasi-statisch und wird über einen Lastfaktor
$\lambda(t)$ (stückweise lineare Lastkurve, `*AMPLITUDE`) gesteuert:

```math
\bar{\mathbf u}(t) = \lambda(t)\,\hat{\mathbf u},
\qquad
\bar{\mathbf F}(t) = \lambda(t)\,\hat{\mathbf F},
\qquad
\mathbf u_R(t) = \lambda(t)\,\hat{\mathbf u}_R \ \ (\text{starrer Körper}).
```

Die Volumenkraft $\mathbf b$ (`*DLOAD`) wird **nicht** mit $\lambda(t)$
skaliert, sie wirkt in jedem Inkrement voll.

### 1.3 Materialgesetz: Hooke (isotrop, linear elastisch)

Aus der Verzerrungsenergiedichte

```math
\psi(\boldsymbol\varepsilon) = \mu\,\boldsymbol\varepsilon:\boldsymbol\varepsilon
+ \tfrac12\lambda\,(\operatorname{tr}\boldsymbol\varepsilon)^2
```

folgen Spannung und Materialtangente

```math
\boldsymbol\sigma = \frac{\partial\psi}{\partial\boldsymbol\varepsilon}
= 2\mu\,\boldsymbol\varepsilon + \lambda\,\operatorname{tr}(\boldsymbol\varepsilon)\,\mathbf I,
\qquad
\mathbb C_{ijkl} = \frac{\partial\sigma_{ij}}{\partial\varepsilon_{kl}}
= \mu\left(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk}\right) + \lambda\,\delta_{ij}\delta_{kl},
```

mit den Lamé-Konstanten aus Elastizitätsmodul $E$ und Querkontraktionszahl $\nu$:

```math
\mu = \frac{E}{2(1+\nu)},\qquad
\lambda = \frac{E\,\nu}{(1+\nu)(1-2\nu)}.
```

Für den Stab (T1D2) gilt $\sigma = E\,\varepsilon$, Querschnittsfläche $A$
aus `*SOLID SECTION`.

### 1.4 Kontaktmechanik

#### 1.4.1 Normalkontakt: Signorini-Bedingungen

Für einen Punkt der Slave-Fläche wird die **Normalklaffung** $g_N$ zur
Master-Fläche definiert ($g_N<0$: Durchdringung). Mit dem Kontaktdruck
$p_N$ lauten die Kuhn-Tucker-Bedingungen (Signorini):

```math
g_N \ge 0,\qquad p_N \ge 0,\qquad p_N\,g_N = 0 .
```

**Penalty-Regularisierung.** Statt die Ungleichung exakt zu erfüllen, wird
eine kleine Durchdringung zugelassen und bestraft:

```math
\Pi_c = \tfrac12\,\epsilon_N \sum \langle -g_N\rangle^2,
\qquad
p_N = \epsilon_N\,\langle -g_N\rangle,
\qquad
\langle x\rangle = \max(x,0).
```

Für $\epsilon_N\to\infty$ konvergiert die Lösung gegen die Signorini-Lösung;
die verbleibende Durchdringung ist $|g_N| = p_N/\epsilon_N$.

Implementierte Geometrien der Master-Fläche:

| Typ | Klaffung $g_N$ | Normale $\mathbf n$ |
|---|---|---|
| starre Ebene (1D Punkt, 2D Gerade, 3D Ebene) | $(\mathbf x-\mathbf X_R(t))\cdot\mathbf n$ | konstant, vorgegeben |
| starrer Kreis/Kugel, Mittelpunkt $\mathbf c(t)$, Radius $R$ | $\lVert\mathbf x-\mathbf c\rVert - R$ | $(\mathbf x-\mathbf c)/\lVert\mathbf x-\mathbf c\rVert$ |
| deformierbarer Körper (2D, Knoten-zu-Segment) | $(\mathbf x_s-\mathbf x_1)\cdot\mathbf n$ | $\mathbf n = (a_2,-a_1)$, $\mathbf a$ Segmenttangente |

Der starre Körper wird mit $\mathbf X_R(t)=\mathbf X_R+\lambda(t)\hat{\mathbf u}_R$
translatiert. Beim Kreis kann die Kontaktfläche auf einen Halbkreis
$(\mathbf x-\mathbf c)\cdot\mathbf d\ge 0$ eingeschränkt werden.

#### 1.4.2 Tangentialkontakt: Coulomb-Reibung

Mit der Tangentialspannung $\mathbf t_T$ und der Gleitgeschwindigkeit
$\dot{\mathbf g}_T$ lautet das Coulomb-Gesetz

```math
f(\mathbf t_T,p_N) = \lVert\mathbf t_T\rVert - \mu_f\,p_N \le 0,\qquad
\dot{\mathbf g}_T^{s} = \dot\gamma\,\frac{\mathbf t_T}{\lVert\mathbf t_T\rVert},\qquad
\dot\gamma\ge 0,\qquad \dot\gamma\,f = 0 .
```

**Penalty-Regularisierung (Analogie zur Elastoplastizität).** Die
Tangentialklaffung wird additiv in einen elastischen (Haft-) und einen
plastischen (Gleit-) Anteil zerlegt, $\mathbf g_T = \mathbf g_T^{e}+\mathbf g_T^{s}$,
mit $\mathbf t_T = \epsilon_T\,\mathbf g_T^{e}$. Praktisch wird pro
Kontaktknoten ein **Ankerpunkt** (Haftpunkt) auf der Master-Fläche
gespeichert; $\mathbf g_T$ ist der tangentiale Abstand des Slave-Knotens zum
Ankerpunkt. Implizites Euler-Rückwärts-Verfahren (Return-Mapping):

```math
\mathbf t^{tr} = \epsilon_T\,\mathbf g_T,\qquad
f^{tr} = \lVert\mathbf t^{tr}\rVert - \mu_f\,p_N
\quad\Rightarrow\quad
\mathbf t_T =
\begin{cases}
\mathbf t^{tr} & f^{tr}\le 0 \quad\text{(Haften)}\\[2pt]
\mu_f\,p_N\,\dfrac{\mathbf t^{tr}}{\lVert\mathbf t^{tr}\rVert} & f^{tr}>0 \quad\text{(Gleiten)}
\end{cases}
```

Beim Gleiten wird der Ankerpunkt so nachgezogen, dass
$\epsilon_T\,\mathbf g_T = \mathbf t_T$ gilt. Der Ankerpunkt ist eine
**Geschichtsvariable**: er wird nur nach Konvergenz eines Inkrements
übernommen (Reibung ist pfadabhängig, die Lösung hängt von der
Lastinkrementierung ab).

### 1.5 Schwache Form (Prinzip der virtuellen Verschiebungen)

Mit der Testfunktion $\delta\mathbf u$ ($\delta\mathbf u=\mathbf 0$ auf $\Gamma_u$):

```math
G(\mathbf u,\delta\mathbf u)=
\underbrace{\int_\Omega \boldsymbol\sigma:\delta\boldsymbol\varepsilon\,\mathrm dV}_{\text{innere Arbeit}}
-\underbrace{\int_\Omega \mathbf b\cdot\delta\mathbf u\,\mathrm dV}_{\text{Volumenkraft}}
-\underbrace{\sum \bar{\mathbf F}\cdot\delta\mathbf u}_{\text{Knotenlasten}}
+\underbrace{\sum_{\text{aktiv}} \epsilon_N\,g_N\,\delta g_N}_{\text{Normalkontakt}}
+\underbrace{\sum_{\text{aktiv}} \mathbf t_T\cdot\delta\mathbf g_T}_{\text{Reibung}}
= 0 .
```

Für den reibungsfreien Fall ist dies die erste Variation des Gesamtpotentials

```math
\Pi(\mathbf u) = \int_\Omega \psi(\boldsymbol\varepsilon)\,\mathrm dV
- \int_\Omega \mathbf b\cdot\mathbf u\,\mathrm dV - \sum\bar{\mathbf F}\cdot\mathbf u + \Pi_c .
```

Die Reibung besitzt kein Potential (nicht-konservativ), daher ist die
Tangente beim Gleiten unsymmetrisch.

Die Linearisierung $\Delta G$ (Richtungsableitung in Richtung $\Delta\mathbf u$)
liefert die Tangentensteifigkeit für das Newton-Verfahren (Abschnitt 2.5).
Für den Kontakt gilt

```math
\Delta(\epsilon_N g_N\,\delta g_N) = \epsilon_N\,\delta g_N\,\Delta g_N + \epsilon_N\,g_N\,\Delta\delta g_N ,
```

wobei der zweite Term die Änderung der Normalen (Kreis, rotierendes
Master-Segment) enthält.

### 1.6 Lineare Zwangsbedingungen: Tie und Kopplungen

Neben Kontakt können Knoten über lineare Zwangsbedingungen verbunden
werden. Alle haben die Form

```math
\mathbf u_s = \mathbf C\,\mathbf u_m \qquad (\text{abhängige} = \text{Koeffizienten}\times\text{unabhängige Freiheitsgrade}).
```

* **Tie** (unabhängig vernetzte Teile fest verbinden, wie `*TIE` in Abaqus):
  Verschiebungskontinuität $\mathbf u^{(s)} = \mathbf u^{(m)}$ auf der
  Verbindungsfläche, entweder punktweise (node-to-surface) oder im
  integralen Sinn (surface-to-surface, Mortar):
  ```math
  \int_{\Gamma_c} \delta\boldsymbol\lambda\cdot\left(\mathbf u^{(s)}-\mathbf u^{(m)}\right)\mathrm dA = 0 .
  ```
* **Kinematische Kopplung (RBE2):** die Kopplungsknoten folgen der
  (linearisierten) Starrkörperbewegung eines Referenzknotens $R$ mit
  Verschiebung $\mathbf u_R$ und kleiner Rotation $\boldsymbol\theta_R$:
  ```math
  \mathbf u_i = \mathbf u_R + \boldsymbol\theta_R\times(\mathbf X_i-\mathbf X_R).
  ```
* **Verteilende Kopplung (RBE3):** der Referenzknoten bewegt sich mit dem
  gewichteten Mittel der Kopplungsknoten (Gewichte $w_i$, $\sum w_i=1$,
  Schwerpunkt $\mathbf X_c=\sum w_i\mathbf X_i$, $\mathbf r_i=\mathbf X_i-\mathbf X_c$):
  ```math
  \boldsymbol\theta_R = \mathbf J^{-1}\sum_i w_i\,\mathbf r_i\times\mathbf u_i,\qquad
  \mathbf J = \sum_i w_i\left(\lVert\mathbf r_i\rVert^2\mathbf I-\mathbf r_i\otimes\mathbf r_i\right),
  ```
  ```math
  \mathbf u_R = \sum_i w_i\,\mathbf u_i + \boldsymbol\theta_R\times(\mathbf X_R-\mathbf X_c).
  ```
  $\boldsymbol\theta_R$ ist die Rotation der Starrkörperbewegung, die die
  Knotenverschiebungen im gewichteten Kleinste-Quadrate-Sinn am besten
  approximiert. Kräfte und Momente am Referenzknoten werden statisch
  äquivalent verteilt ($\mathbf C^T$), es entsteht keine Zusatzsteifigkeit.

Die Zwangsbedingungen werden exakt durch Elimination der abhängigen
Freiheitsgrade erfüllt (keine Lagrange-Multiplikatoren, kein Penalty),
siehe Abschnitt 2.9.

---

## 2. FE-Diskretisierung und Assemblierung

### 2.1 Isoparametrisches Konzept und Ansatzfunktionen

Geometrie und Verschiebungen werden mit denselben Ansatzfunktionen
interpoliert:

```math
\mathbf X(\boldsymbol\xi) = \sum_{A=1}^{n_{en}} N_A(\boldsymbol\xi)\,\mathbf X_A,
\qquad
\mathbf u^h(\boldsymbol\xi) = \sum_{A=1}^{n_{en}} N_A(\boldsymbol\xi)\,\mathbf u_A,
\qquad \boldsymbol\xi\in[-1,1]^{n_{dm}} .
```

| Elementtyp | `ndm` | `nen` | Ansatzfunktionen $N_A$ | `nqp` |
|---|---|---|---|---|
| T1D2 (Stab) | 1 | 2 | $\tfrac12(1\pm\xi)$ | 1 |
| CPE4 (ebener Verzerrungszustand) | 2 | 4 | $\tfrac14(1+\xi_A\xi)(1+\eta_A\eta)$ | 4 ($2\times2$) |
| C3D8 (Hexaeder) | 3 | 8 | $\tfrac18(1+\xi_A\xi)(1+\eta_A\eta)(1+\zeta_A\zeta)$ | 8 ($2\times2\times2$) |

Knotenreihenfolge im Elternelement: gegen den Uhrzeigersinn
$(-1,-1),(1,-1),(1,1),(-1,1)$, beim Hexaeder zuerst die untere
($\zeta=-1$), dann die obere Fläche.

**Jacobi-Matrix und Gradienten:**

```math
J_{ij} = \frac{\partial X_i}{\partial\xi_j} = \sum_A X_{iA}\,\frac{\partial N_A}{\partial\xi_j},
\qquad
\frac{\partial N_A}{\partial X_j} = \frac{\partial N_A}{\partial\xi_k}\,\left(J^{-1}\right)_{kj},
\qquad
\mathrm dV = \det\mathbf J\;\mathrm d\xi .
```

Für $\det\mathbf J\le 0$ (verzerrtes Element) bricht das Programm ab.

**Verschiebungsgradient und Verzerrung im Gaußpunkt:**

```math
(\nabla\mathbf u^h)_{ij} = \sum_A u_{iA}\,\frac{\partial N_A}{\partial X_j},
\qquad
\boldsymbol\varepsilon^h = \operatorname{sym}(\nabla\mathbf u^h).
```

### 2.2 Numerische Integration (Gauß-Legendre)

```math
\int_{\Omega_e} f\,\mathrm dV \approx \sum_{q=1}^{n_{qp}} f(\boldsymbol\xi_q)\,\det\mathbf J(\boldsymbol\xi_q)\,w_q
```

* 1D: 1 Punkt, $\xi=0$, $w=2$ (exakt für das lineare Element).
* 2D: $2\times2$ Punkte $(\pm1/\sqrt3,\pm1/\sqrt3)$, $w=1$ (Vollintegration).
* 3D: $2\times2\times2$ Punkte, $w=1$.
* 2D mit `nqp=1` (Punkt im Ursprung, $w=4$) ist vorhanden, wird von den
  Elementtypen aber nicht genutzt.

Für die Mortar-Integration der Ties werden höhere Regeln verwendet
(3-Punkt-Gauß auf Linien, 7-Punkt-Regel auf Dreiecken, exakt bis Grad 5).

### 2.3 Elementvektoren und Elementsteifigkeit

Einsetzen des Ansatzes in die schwache Form liefert für jedes Element
(Vorzeichenkonvention des Codes: die innere Kraft wird **negativ**
gespeichert):

```math
\mathbf f^{int}_{e,A} = -\int_{\Omega_e} \boldsymbol\sigma\,\nabla N_A\,\mathrm dV
\qquad\left(f^{int}_{e,Ai} = -\int_{\Omega_e}\sigma_{ij}\,N_{A,j}\,\mathrm dV\right),
```

```math
\mathbf f^{vol}_{e,A} = \int_{\Omega_e} N_A\,\mathbf b\,\mathrm dV,
```

```math
\mathbf K_{e,AB} = \int_{\Omega_e} \nabla N_A\cdot\mathbb C\cdot\nabla N_B\,\mathrm dV
\qquad\left(K_{e,AiBj} = \int_{\Omega_e} N_{A,k}\,\mathbb C_{ikjl}\,N_{B,l}\,\mathrm dV\right).
```

Für den Stab (T1D2): $\mathrm dV = A\,\mathrm dX$,
$f^{int}_{e,A} = -\int\sigma\,N_{A,X}\,A\,\mathrm dX$,
$K_{e,AB}=\int N_{A,X}\,E\,N_{B,X}\,A\,\mathrm dX$.

Zusätzlich speichert das Element in den Zustandsvariablen `statVar` die
volumengemittelte Spannung und das Elementvolumen (für die Ausgabe):

```math
\bar{\boldsymbol\sigma}_e = \frac{1}{V_e}\sum_q \boldsymbol\sigma(\boldsymbol\xi_q)\,\mathrm dV_q,
\qquad V_e = \sum_q \mathrm dV_q .
```

Lokale Freiheitsgradreihenfolge im Element: $[u_{1,1},u_{1,2},\dots,u_{2,1},\dots]$,
d. h. Index `aa*ndm + i` für Knoten `aa`, Richtung `i`.

### 2.4 Assemblierung

Globaler Freiheitsgrad (0-basiert) von Knoten $A$ (1-basiert), Richtung $i$:

```math
\text{gdof}(A,i) = (A-1)\cdot n_{df} + (i-1).
```

Die Inzidenz (`elements[e].edof`) bildet lokale auf globale Freiheitsgrade
ab. Die Assemblierung ist die Summe über alle Elemente

```math
\mathbf f^{int} = \mathop{\mathsf A}_{e=1}^{n_{el}} \mathbf f^{int}_e,\qquad
\mathbf f^{vol} = \mathop{\mathsf A}_{e=1}^{n_{el}} \mathbf f^{vol}_e,\qquad
\mathbf K = \mathop{\mathsf A}_{e=1}^{n_{el}} \mathbf K_e ,
```

im Code einfach `fint[gdof] += finte` und `K[np.ix_(gdof,gdof)] += Ke`.
Die Kontaktelemente werden nach der Elementschleife in dieselben globalen
Größen `fcont` bzw. `K` einsortiert. Die Matrizen sind dicht (`numpy`),
was für die kleinen Testbeispiele ausreicht.

Rotationsfreiheitsgrade der Referenzknoten von Kopplungen werden **hinten**
an den globalen Vektor angehängt (Index $\ge n_{df}\,n_{np}$), da die
Kontinuumselemente keine Rotationen besitzen.

### 2.5 Residuum, Newton-Raphson-Verfahren und Lastinkremente

**Residuum** (Ungleichgewicht) und **Tangente**:

```math
\mathbf R(\mathbf u) = \mathbf f^{int}(\mathbf u) + \mathbf f^{vol} + \mathbf f^{sur}(t) + \mathbf f^{dyn} + \mathbf f^{cont}(\mathbf u),
\qquad
\mathbf K = -\frac{\partial\mathbf R}{\partial\mathbf u}
= \mathbf K^{mat} + \mathbf K^{cont} .
```

(`fint` ist bereits negativ, `fsur` sind die Knotenlasten `*CLOAD`.)

**Lastschritte:** $t_n = n\,\Delta t$, $n=1,\dots,\min(\text{maxstep}, t_{end}/\Delta t)$.
Am Beginn jedes Inkrements:

1. $\lambda_n=\lambda(t_n)$ aus der Lastkurve (lineare Interpolation, außerhalb konstant),
2. $\mathbf f^{sur}=\lambda_n\hat{\mathbf F}$, $\mathbf u_D=\lambda_n\hat{\mathbf u}$ (Dirichlet-Werte direkt gesetzt),
3. abhängige Freiheitsgrade konsistent setzen: $\mathbf u_s=\mathbf C\mathbf u_m$.

**Newton-Iteration** (bis $\lVert\mathbf R_F\rVert_2\le$ `tol` oder `maxiter`):

```math
\mathbf K_{FF}^{(k)}\,\Delta\mathbf u_F = \mathbf R_F^{(k)},
\qquad
\mathbf u_F^{(k+1)} = \mathbf u_F^{(k)} + \alpha\,\Delta\mathbf u_F ,
```

mit $F$ = freie Freiheitsgrade (alle ohne Dirichlet-Randbedingung). Die
Dirichlet-Freiheitsgrade werden aus dem Gleichungssystem gestrichen
(Elimination), da ihre Werte zu Beginn des Inkrements schon gesetzt sind.
Ohne Kontakt ist das Problem linear und konvergiert nach einer Iteration.
Die Schrittweite $\alpha=1$, außer bei Reibung (Abschnitt 2.8).

Nach Konvergenz: $\mathbf u_n \leftarrow \mathbf u$ (`u[:,1]=u[:,0]`),
Zustandsvariablen und Reib-Ankerpunkte werden übernommen.

**Reaktionskräfte** an den Dirichlet-Freiheitsgraden (Gleichgewicht):

```math
\mathbf f^{reac}_D = -\mathbf R_D = -\left(\mathbf f^{int}+\mathbf f^{vol}+\mathbf f^{sur}+\mathbf f^{dyn}+\mathbf f^{cont}\right)_D .
```

Das lineare Gleichungssystem wird mit `numpy.linalg.solve` gelöst; vorher
wird geprüft, ob Freiheitsgrade ohne Steifigkeit existieren (z. B.
nicht verbundene Knoten oder nicht gekoppelte Rotationen) und ob das
System singulär ist (Starrkörperbewegung).

### 2.6 Penalty-Kontakt mit starrem Körper (Knoten-zu-Starrfläche)

Für jeden Slave-Knoten $A$ mit $\mathbf x_A=\mathbf X_A+\mathbf u_A$ und
$g_N<0$ (aktiv) gilt (Herleitung aus $\Pi_c=\tfrac12\epsilon_N g_N^2$):

```math
\mathbf f^{cont}_A = -\epsilon_N\,g_N\,\mathbf n,
\qquad
\mathbf K^{cont}_{AA} = \epsilon_N\left(\mathbf n\otimes\mathbf n + g_N\,\frac{\partial\mathbf n}{\partial\mathbf x}\right).
```

* Ebene: $\partial\mathbf n/\partial\mathbf x = \mathbf 0$ $\Rightarrow$ $\mathbf K_{AA}=\epsilon_N\,\mathbf n\otimes\mathbf n$.
* Kreis/Kugel mit $d=\lVert\mathbf x-\mathbf c\rVert$:
  ```math
  \frac{\partial\mathbf n}{\partial\mathbf x} = \frac{1}{d}\left(\mathbf I-\mathbf n\otimes\mathbf n\right),
  \qquad
  \mathbf K_{AA} = \epsilon_N\left(\mathbf n\otimes\mathbf n + \frac{g_N}{d}\left(\mathbf I-\mathbf n\otimes\mathbf n\right)\right).
  ```

Der Kontaktbeitrag koppelt nur die Freiheitsgrade des Slave-Knotens selbst
(der starre Körper hat keine Unbekannten; seine Bewegung ist vorgegeben).

### 2.7 Penalty-Kontakt zwischen deformierbaren Körpern: Knoten-zu-Segment (2D)

**Kinematik.** Slave-Knoten $\mathbf x_s$, lineares Master-Segment
$\mathbf x_1\to\mathbf x_2$ (Momentankonfiguration):

```math
l = \lVert\mathbf x_2-\mathbf x_1\rVert,\quad
\mathbf a = \frac{\mathbf x_2-\mathbf x_1}{l},\quad
\mathbf n = (a_2,\,-a_1),\quad
\xi = \frac{(\mathbf x_s-\mathbf x_1)\cdot\mathbf a}{l},\quad
g_N = (\mathbf x_s-\mathbf x_1)\cdot\mathbf n .
```

Die Master-Segmente müssen gegen den Uhrzeigersinn um den Master-Körper
orientiert sein, damit $\mathbf n$ nach außen zeigt. Kontakt ist aktiv für
$0\le\xi\le1$ und $g_N<0$.

**Suche:** Für jeden Slave-Knoten werden alle Segmente geprüft
(Brute-Force); gewählt wird das Segment mit gültiger Projektion
$0\le\xi\le1$ und kleinstem $|g_N|$.

**Variation und Linearisierung** (vgl. Wriggers, *Computational Contact
Mechanics*). Mit dem Kontakt-Freiheitsgradvektor
$\mathbf u_c=[\mathbf u_s,\mathbf u_1,\mathbf u_2]$ (6 Komponenten) und

```math
\mathbf N = \begin{bmatrix}\mathbf n\\ -(1-\xi)\mathbf n\\ -\xi\,\mathbf n\end{bmatrix},\qquad
\mathbf T = \begin{bmatrix}\mathbf a\\ -(1-\xi)\mathbf a\\ -\xi\,\mathbf a\end{bmatrix},\qquad
\mathbf N_0 = \begin{bmatrix}\mathbf 0\\ -\mathbf n\\ \mathbf n\end{bmatrix}
```

gilt

```math
\delta g_N = \mathbf N\cdot\delta\mathbf u_c,
\qquad
\Delta\delta g_N = -\frac{1}{l}\left(\mathbf T\otimes\mathbf N_0+\mathbf N_0\otimes\mathbf T\right) - \frac{g_N}{l^2}\,\mathbf N_0\otimes\mathbf N_0 .
```

Damit Kontaktkraft und konsistente Kontaktsteifigkeit des NTS-Elements:

```math
\mathbf f^{c} = -\epsilon_N\,g_N\,\mathbf N,
\qquad
\mathbf K^{c} = \epsilon_N\left(\mathbf N\otimes\mathbf N - \frac{g_N}{l}\left(\mathbf T\otimes\mathbf N_0+\mathbf N_0\otimes\mathbf T\right) - \frac{g_N^2}{l^2}\,\mathbf N_0\otimes\mathbf N_0\right).
```

Die beiden letzten Terme beschreiben die Rotation des Master-Segments; sie
sind für quadratische Konvergenz des Newton-Verfahrens nötig.

**Mehrere Kontaktpaare:** jedes Paar wird unabhängig ausgewertet und
addiert seine Beiträge zu $\mathbf f^{cont}$ und $\mathbf K$.

### 2.8 Reibung: diskrete Formulierung

Normaldruck $p = -\epsilon_N\,g_N>0$, Reibkraft im Residuum
$\mathbf f \mathrel{+}= -t\,\partial g_T/\partial\mathbf u$, Tangente
$\mathbf K \mathrel{+}= \partial(t\,\partial g_T/\partial\mathbf u)/\partial\mathbf u$
(im Allgemeinen unsymmetrisch).

#### a) Knoten-zu-Segment (2D)

Ankerpunkt: konvektive Koordinate $\xi_0$ auf dem Master-Segment
(materieller Punkt der Master-Fläche).

```math
g_T = (\mathbf x_s-\mathbf x_1)\cdot\mathbf a - \xi_0\,l \;=\; l\,(\xi-\xi_0),
\qquad
\delta g_T = \mathbf T_0\cdot\delta\mathbf u_c,
\qquad
\mathbf T_0 = \begin{bmatrix}\mathbf a\\ -(1-\xi_0)\mathbf a\\ -\xi_0\mathbf a\end{bmatrix} + \frac{g_N}{l}\,\mathbf N_0 .
```

Mit $\mathbf A_1=[\mathbf 0,-\mathbf a,\mathbf a]$ ($\delta l=\mathbf A_1\cdot\delta\mathbf u_c$)
und $\mathbf B=[\mathbf n,-(1-\xi_0)\mathbf n,-\xi_0\mathbf n]$:

```math
\frac{\partial\mathbf T_0}{\partial\mathbf u_c}
= \frac1l\,\mathbf B\otimes\mathbf N_0
+ \mathbf N_0\otimes\left(\frac{\mathbf N}{l}-\frac{g_N}{l^2}\mathbf A_1\right)
- \frac{g_N}{l^2}\,\mathbf A_1\otimes\mathbf N_0 .
```

Return-Mapping mit $t^{tr}=\epsilon_T\,g_T$:

| Zustand | Kraft $t$ | Residuum | Tangente |
|---|---|---|---|
| Haften $\lvert t^{tr}\rvert\le\mu_f p$ | $t^{tr}$ | $-t\,\mathbf T_0$ | $\epsilon_T\,\mathbf T_0\otimes\mathbf T_0 + t\,\partial\mathbf T_0/\partial\mathbf u_c$ |
| Gleiten | $\mu_f\,p\,s$, $s=\operatorname{sign}(t^{tr})$ | $-t\,\mathbf T_0$ | $-\mu_f\,\epsilon_N\,s\,\mathbf T_0\otimes\mathbf N + t\,\partial\mathbf T_0/\partial\mathbf u_c$ |

Neuer Ankerpunkt: $\xi_0^{new}=\xi - t/(\epsilon_T\,l)$. Wechselt der Knoten
das Segment, wird der materielle Ankerpunkt des alten Segments auf das
neue projiziert. Ein neuer Kontakt erhält den Ankerpunkt an der Position
des Knotens am Inkrementbeginn.

#### b) Starre Ebene / Kreis (2D, 3D)

Ankerpunkt $\mathbf X_0$ fest im starren Körper, aktuelle Lage
$\mathbf x_0=\mathbf X_0+\mathbf u_R(t)$, $\mathbf d=\mathbf x-\mathbf x_0$:

```math
\mathbf P = \mathbf I-\mathbf n\otimes\mathbf n,\quad
\mathbf C_n = \frac{\partial\mathbf n}{\partial\mathbf x},\quad
\mathbf g_T = \mathbf P\,\mathbf d,\quad
\frac{\partial\mathbf g_T}{\partial\mathbf u} = \mathbf G = \mathbf P - (\mathbf n\cdot\mathbf d)\,\mathbf C_n - \mathbf n\otimes(\mathbf C_n\mathbf d).
```

```math
\text{Haften:}\quad \mathbf t=\epsilon_T\,\mathbf g_T,\quad \mathbf K=\epsilon_T\,\mathbf G;
\qquad
\text{Gleiten:}\quad \mathbf e=\frac{\mathbf t^{tr}}{\lVert\mathbf t^{tr}\rVert},\quad \mathbf t=\mu_f p\,\mathbf e,
```

```math
\mathbf K = -\mu_f\,\epsilon_N\,\mathbf e\otimes\mathbf n + \frac{\mu_f\,p}{\lVert\mathbf t^{tr}\rVert}\,\epsilon_T\left(\mathbf I-\mathbf e\otimes\mathbf e\right)\mathbf G .
```

Residuumsbeitrag $-\mathbf t$, neuer Ankerpunkt $\mathbf x_0^{new}=\mathbf x-\mathbf t/\epsilon_T$.

#### c) Stabilisierung der Newton-Iteration

Der Haft/Gleit-Wechsel ist nicht glatt. Zwei Maßnahmen verändern nur den
Lösungsweg, nicht die Lösung:

1. **Tangentenwahl** (`TANGENT='previous'`): die Gleittangente (ohne
   tangentiale Steifigkeit) wird nur benutzt, wenn der Knoten bereits in der
   vorherigen Iteration in dieselbe Richtung geglitten ist; sonst die
   Haft-Tangente. Der Prädiktor (Iteration 0, alter Kontaktdruck) zählt
   nicht. Bleiben die Zustände stehen, ist die Tangente konsistent
   (quadratische Konvergenz).
2. **Schrittweitensteuerung:** würde ein gleitender Knoten über seinen
   schmalen Haftbereich (Breite $2\mu_f p/\epsilon_T$) hinweg in die
   Gegenrichtung springen, wird der Newton-Schritt verkürzt, so dass er
   (linearisiert) gerade den Rand erreicht:
   ```math
   g_s + \alpha\,\Delta g_s = \frac{\mu_f\,p}{\epsilon_T}
   \;\Rightarrow\;
   \alpha = \max\!\left(\frac{g_s-\mu_f p/\epsilon_T}{-\Delta g_s},\ \alpha_{min}\right),\qquad \alpha_{min}=10^{-3}.
   ```

### 2.9 Elimination der linearen Zwangsbedingungen (Tie, RBE2, RBE3)

#### a) Kopplungskoeffizienten der Ties

* **node-to-surface:** jeder Slave-Knoten wird auf die Master-Linie bzw.
  -Fläche projiziert (Linie: geschlossen; bilineares Viereck:
  Newton-Iteration für $\min\tfrac12\lVert\mathbf x(\xi,\eta)-\mathbf p\rVert^2$),
  ```math
  \mathbf u_s = \sum_a N_a(\xi_p)\,\mathbf u_a .
  ```
* **surface-to-surface (Mortar):**
  ```math
  \mathbf D\,\mathbf u_s = \mathbf M\,\mathbf u_m,\qquad
  D_{ij} = \int_{\Gamma_c} N^s_i N^s_j\,\mathrm dA,\qquad
  M_{ik} = \int_{\Gamma_c} N^s_i N^m_k\,\mathrm dA,\qquad
  \mathbf C = \mathbf D^{-1}\mathbf M .
  ```
  Integriert wird segmentbasiert über die Überlappung von Slave- und
  Master-Facetten (3D: Clipping der Vierecke nach Sutherland–Hodgman in der
  Hilfsebene des Slave-Facets, Triangulierung, 7-Punkt-Regel). Dadurch
  besteht die Formulierung den Patch-Test auch bei nicht passenden Netzen.

`ADJUST=YES` verschiebt die Slave-Knoten auf die Master-Fläche; Knoten
außerhalb der Positionstoleranz (Standard 5 % der Facettengröße) werden
nicht verbunden.

#### b) Kopplungskoeffizienten der Kopplungen

* **RBE2:** abhängig sind die Kopplungsknoten,
  $\mathbf u_i = \mathbf u_R - [\mathbf r_i]_\times\,\boldsymbol\theta_R$ mit $[\mathbf r]_\times\mathbf v=\mathbf r\times\mathbf v$.
* **RBE3:** abhängig ist der Referenzknoten,
  ```math
  \boldsymbol\theta_R = \sum_i \mathbf G_i\,\mathbf u_i,\quad \mathbf G_i = w_i\,\mathbf J^{-1}[\mathbf r_i]_\times,
  \qquad
  \mathbf u_R = \sum_i\left(w_i\mathbf I - [\mathbf X_R-\mathbf X_c]_\times\,\mathbf G_i\right)\mathbf u_i .
  ```
  Gewichte $w_i = A_i\,f(r_i/r_0)$ mit Einzugsfläche $A_i$ und
  $f\in\{1,\ 1-x,\ 1-x^2,\ 1-3x^2+2x^3\}$ (UNIFORM, LINEAR, QUADRATIC,
  CUBIC), anschließend normiert. In 2D wird nur die Rotation um $z$
  verwendet; $\mathbf J^{-1}$ ist eine Pseudoinverse, nicht definierte
  Rotationen (alle Knoten auf einer Linie) führen zu einer Fehlermeldung.

#### c) Transformationsmatrix und reduziertes System

Alle Zwangsbedingungen werden zeilenweise in eine Abhängigkeitsmatrix
$\mathbf A$ geschrieben (Einheitsmatrix, Zeile des abhängigen
Freiheitsgrades durch seine Koeffizienten ersetzt). Verkettete
Bedingungen (ein Master ist selbst abhängig) werden durch wiederholte
Multiplikation $\mathbf T\leftarrow\mathbf A\,\mathbf T$ aufgelöst, bis keine
Spalte eines abhängigen Freiheitsgrades mehr besetzt ist (sonst: zyklisch
→ Fehler). Ergebnis:

```math
\mathbf u = \mathbf T\,\mathbf u_I,
\qquad
\Delta\mathbf u = \mathbf T_F\,\Delta\mathbf u_F
\quad(\mathbf T_F:\ \text{Spalten der freien unabhängigen Freiheitsgrade}).
```

Eingesetzt in $\delta\mathbf u^T(\mathbf R - \mathbf K\Delta\mathbf u)=0$ mit
$\delta\mathbf u=\mathbf T_F\,\delta\mathbf u_F$:

```math
\left(\mathbf T_F^T\,\mathbf K\,\mathbf T_F\right)\Delta\mathbf u_F = \mathbf T_F^T\,\mathbf R,
\qquad
\mathbf u \leftarrow \mathbf u + \mathbf T_F\,\Delta\mathbf u_F .
```

Konvergenzkriterium ist $\lVert\mathbf T_F^T\mathbf R\rVert_2$. Nach
Konvergenz:

```math
\mathbf f^{reac}_D = -\left(\mathbf T^T\mathbf R\right)_D,
\qquad
\mathbf f^{constraint} = -\mathbf R\big|_{\text{Tie-/Kopplungs-Freiheitsgrade}}
\quad(\text{mit } \mathbf T^T\mathbf f^{constraint}=\mathbf 0).
```

Regeln: eine Dirichlet-Randbedingung auf einem Tie-Slave entfernt den Tie
für diesen Freiheitsgrad (Warnung, wie Abaqus). Bei RBE2-Kopplungsknoten
oder RBE3-Referenzknoten ist das nicht möglich (Fehlermeldung, da Lagrange-
Multiplikatoren nötig wären). Ein Knoten darf nur in einer Bedingung
abhängig sein.

### 2.10 Gesamtalgorithmus

```
read_inp                                   Eingabe (.inp)
rotation_dofs, tie_preprocessing,          Zwangsbedingungen: Koeffizienten C
coupling_preprocessing
input_data                                 Elemente, edof, Dirichlet/Neumann-dofs
tie_transformation                         T, T_F
for n = 1..nsteps:                         Lastinkremente
    λ_n = λ(t_n);  f_sur = λ_n F̂;  u_D = λ_n û;  u_s = C u_m
    while ||R|| > tol:                     Newton
        assembly           -> f_int, f_vol, K            (Elemente)
        contact_rigid/nts  -> f_cont, K += K_cont        (+ Reibung)
        R = f_int + f_vol + f_sur + f_dyn + f_cont
        solve:  K_FF Δu_F = R_F   bzw.  T_F^T K T_F Δu_F = T_F^T R
        Reibung: Schrittweite α
    u_n = u;  friction_commit;  statVar0 = statVar
    Reaktionen, Zwangskräfte, Ausgabe (.vtu, .vtp, Terminal)
```

---

## 3. Positionen im Code

### 3.1 Verzeichnisstruktur

| Datei | Inhalt |
|---|---|
| [`FEM.py`](../../FEM.py) | Hauptprogramm: Inkremente, Newton-Iteration, Ausgabe |
| [`src_FEM/main/read_inp.py`](../../src_FEM/main/read_inp.py) | Einlesen des Abaqus-ähnlichen `.inp`-Formats |
| [`src_FEM/main/get_input.py`](../../src_FEM/main/get_input.py) | Aufbau der Element-, Material-, Löser- und Kontaktstrukturen |
| [`src_FEM/main/structs.py`](../../src_FEM/main/structs.py) | leere Containerklassen (`element`, `mat_param`, `solve_param`, `contact_param`) |
| [`src_FEM/main/assembly.py`](../../src_FEM/main/assembly.py) | Elementschleife und Assemblierung |
| [`src_FEM/main/solve.py`](../../src_FEM/main/solve.py) | Lösen des (reduzierten) linearen Systems |
| [`src_FEM/main/tie_constraint.py`](../../src_FEM/main/tie_constraint.py) | Tie (NTS, Mortar) und Elimination aller Zwangsbedingungen |
| [`src_FEM/main/coupling_constraint.py`](../../src_FEM/main/coupling_constraint.py) | Kopplungen RBE2/RBE3, Rotationsfreiheitsgrade |
| [`src_FEM/main/help_functions.py`](../../src_FEM/main/help_functions.py) | Lastkurve $\lambda(t)$ |
| [`src_FEM/element/ansatz_function.py`](../../src_FEM/element/ansatz_function.py) | Gaußpunkte und Ansatzfunktionen |
| [`src_FEM/element/element_linear_elastic.py`](../../src_FEM/element/element_linear_elastic.py) | Kontinuumselement 2D/3D |
| [`src_FEM/element/element_linear_elastic_1d.py`](../../src_FEM/element/element_linear_elastic_1d.py) | Stabelement 1D |
| [`src_FEM/element/hook_material.py`](../../src_FEM/element/hook_material.py) | Hooke-Material |
| [`src_FEM/contact/penalty_contact_rigid.py`](../../src_FEM/contact/penalty_contact_rigid.py) | Kontakt mit starrer Ebene / Kreis |
| [`src_FEM/contact/penalty_contact_nts.py`](../../src_FEM/contact/penalty_contact_nts.py) | Knoten-zu-Segment-Kontakt (2D) |
| [`src_FEM/contact/friction.py`](../../src_FEM/contact/friction.py) | Coulomb-Reibung, Stabilisierung, Commit |
| `src_FEM/main/output_vtk.py`, `create_unstructuredgrid_vtk.py`, `output_terminal.py`, `src_FEM/contact/output_rigid_vtk.py` | Ausgabe |
| `examples/`, `tests/` | Beispiel-Eingabedateien, pytest-Tests |

### 3.2 Programmablauf in `FEM.py`

| Schritt | Abschnitt | Position |
|---|---|---|
| Einlesen | – | [`FEM.py:85`](../../FEM.py#L85) `read_inp` |
| Rotationsfreiheitsgrade der Referenzknoten | 2.4 | [`FEM.py:88`](../../FEM.py#L88) |
| Tie-Koeffizienten (vor `input_data`, da Knoten verschoben werden können) | 2.9a | [`FEM.py:92`](../../FEM.py#L92) |
| Kopplungskoeffizienten | 2.9b | [`FEM.py:95`](../../FEM.py#L95) |
| Element- und Freiheitsgradstrukturen | 2.4 | [`FEM.py:97`](../../FEM.py#L97) `input_data` |
| Transformationsmatrix $\mathbf T$ | 2.9c | [`FEM.py:107`](../../FEM.py#L107) |
| Kontaktpaare anlegen | 1.4 | [`FEM.py:112-119`](../../FEM.py#L112-L119) |
| Verschiebungsvektor `u` (aktuell / konvergiert) | 2.5 | [`FEM.py:132`](../../FEM.py#L132) |
| Lastschrittschleife, $\lambda(t_n)$ | 2.5 | [`FEM.py:137-139`](../../FEM.py#L137-L139) |
| Neumann-Last $\lambda\hat{\mathbf F}$, Dirichlet-Werte $\lambda\hat{\mathbf u}$ | 1.2 | [`FEM.py:145`](../../FEM.py#L145), [`FEM.py:148`](../../FEM.py#L148) |
| $\mathbf u_s=\mathbf C\mathbf u_m$ setzen | 2.9c | [`FEM.py:151`](../../FEM.py#L151) |
| Newton-Schleife | 2.5 | [`FEM.py:157`](../../FEM.py#L157) |
| Assemblierung Elemente | 2.3/2.4 | [`FEM.py:166`](../../FEM.py#L166) |
| Kontaktbeiträge je Paar | 2.6/2.7 | [`FEM.py:173-184`](../../FEM.py#L173-L184) |
| Residuum $\mathbf R$ | 2.5 | [`FEM.py:188-190`](../../FEM.py#L188-L190) |
| Lösen und Update | 2.5/2.9c | [`FEM.py:194`](../../FEM.py#L194) |
| Reibung: Schrittweite $\alpha$ | 2.8c | [`FEM.py:199-204`](../../FEM.py#L199-L204) |
| Übernahme nach Konvergenz (u, Ankerpunkte, statVar) | 2.5/2.8 | [`FEM.py:225-229`](../../FEM.py#L225-L229) |
| Reaktionskräfte | 2.5/2.9c | [`FEM.py:233-239`](../../FEM.py#L233-L239) |
| Zwangskräfte | 2.9c | [`FEM.py:242`](../../FEM.py#L242) |
| Ausgabe | – | [`FEM.py:259`](../../FEM.py#L259) ff. |

### 3.3 Gleichungen → Code

#### Kontinuum, Material, Element

| Gleichung | Abschnitt | Position |
|---|---|---|
| Gaußpunkte und Gewichte | 2.2 | [`ansatz_function.py:18`](../../src_FEM/element/ansatz_function.py#L18) |
| Ansatzfunktionen $N_A$, $\partial N_A/\partial\xi$ (1D/2D/3D) | 2.1 | [`ansatz_function.py:65`](../../src_FEM/element/ansatz_function.py#L65) (1D: Z. 71, 2D: Z. 81, 3D: Z. 99) |
| Lamé-Konstanten $\mu,\lambda$ | 1.3 | [`hook_material.py:26-28`](../../src_FEM/element/hook_material.py#L26-L28) |
| $\boldsymbol\sigma = 2\mu\boldsymbol\varepsilon+\lambda\,\mathrm{tr}\boldsymbol\varepsilon\,\mathbf I$ | 1.3 | [`hook_material.py:33`](../../src_FEM/element/hook_material.py#L33) |
| $\mathbb C_{ijkl}$ | 1.3 | [`hook_material.py:34-35`](../../src_FEM/element/hook_material.py#L34-L35) |
| Jacobi-Matrix $\mathbf J$, $\det\mathbf J$, Abbruch bei $\det\mathbf J\le0$ | 2.1 | [`element_linear_elastic.py:54-60`](../../src_FEM/element/element_linear_elastic.py#L54-L60) |
| $\mathrm dV=\det\mathbf J\,w_q$ | 2.2 | [`element_linear_elastic.py:63`](../../src_FEM/element/element_linear_elastic.py#L63) |
| $\nabla N_A = \partial N_A/\partial\xi\cdot\mathbf J^{-1}$ | 2.1 | [`element_linear_elastic.py:70`](../../src_FEM/element/element_linear_elastic.py#L70) |
| $\nabla\mathbf u^h$, $\boldsymbol\varepsilon^h$ | 1.1/2.1 | [`element_linear_elastic.py:73-76`](../../src_FEM/element/element_linear_elastic.py#L73-L76) |
| Materialaufruf | 1.3 | [`element_linear_elastic.py:79`](../../src_FEM/element/element_linear_elastic.py#L79) |
| gemittelte Spannung, Volumen (`statVar`) | 2.3 | [`element_linear_elastic.py:82-89`](../../src_FEM/element/element_linear_elastic.py#L82-L89) |
| $\mathbf f^{vol}_{e,A}$ | 2.3 | [`element_linear_elastic.py:95`](../../src_FEM/element/element_linear_elastic.py#L95) |
| $\mathbf f^{int}_{e,A}$ | 2.3 | [`element_linear_elastic.py:96-97`](../../src_FEM/element/element_linear_elastic.py#L96-L97) |
| $K_{e,AiBj}=\int N_{A,k}\mathbb C_{ikjl}N_{B,l}\mathrm dV$ (`Ke4`, `einsum`) | 2.3 | [`element_linear_elastic.py:22`](../../src_FEM/element/element_linear_elastic.py#L22), [`:102-103`](../../src_FEM/element/element_linear_elastic.py#L102-L103) |
| Stab: $\mathrm dV = A\,\mathrm dX$ | 2.3 | [`element_linear_elastic_1d.py:59`](../../src_FEM/element/element_linear_elastic_1d.py#L59) |
| Stab: $\varepsilon$, $\sigma=E\varepsilon$ | 1.3 | [`element_linear_elastic_1d.py:72-77`](../../src_FEM/element/element_linear_elastic_1d.py#L72-L77) |
| Stab: $\mathbf f^{int}_e$, $\mathbf K_e$ | 2.3 | [`element_linear_elastic_1d.py:94`](../../src_FEM/element/element_linear_elastic_1d.py#L94), [`:99-100`](../../src_FEM/element/element_linear_elastic_1d.py#L99-L100) |

#### Assemblierung und Lösung

| Gleichung | Abschnitt | Position |
|---|---|---|
| Elementtypen (`ndm`, `nen`, `nqp`, `nst`, `Element_type`) | 2.1 | [`read_inp.py:127-131`](../../src_FEM/main/read_inp.py#L127-L131) |
| Inzidenz `edof` = $(A-1)n_{df}+i-1$ | 2.4 | [`get_input.py:52-55`](../../src_FEM/main/get_input.py#L52-L55) |
| Freie / Dirichlet-Freiheitsgrade | 2.5 | [`get_input.py:73-92`](../../src_FEM/main/get_input.py#L73-L92) |
| Elementschleife, Auswahl der Elementroutine | 2.4 | [`assembly.py:26-52`](../../src_FEM/main/assembly.py#L26-L52) |
| Assemblierungsoperator $\mathsf A$ | 2.4 | [`assembly.py:57-62`](../../src_FEM/main/assembly.py#L57-L62) |
| Lastkurve $\lambda(t)$ | 1.2 | [`help_functions.py:13`](../../src_FEM/main/help_functions.py#L13) |
| $\mathbf K_{FF}\Delta\mathbf u_F=\mathbf R_F$, Update | 2.5 | [`solve.py:43-69`](../../src_FEM/main/solve.py#L43-L69) |
| Prüfung auf fehlende Steifigkeit / Singularität | 2.5 | [`solve.py:19`](../../src_FEM/main/solve.py#L19) |
| $\mathbf T_F^T\mathbf K\mathbf T_F\,\Delta\mathbf u_F=\mathbf T_F^T\mathbf R$ | 2.9c | [`solve.py:72-93`](../../src_FEM/main/solve.py#L72-L93) |

#### Kontakt und Reibung

| Gleichung | Abschnitt | Position |
|---|---|---|
| Kontaktparameter, Plausibilitätsprüfungen, Reib-Historie | 1.4 | [`get_input.py:134`](../../src_FEM/main/get_input.py#L134) `input_contact` |
| Starre Ebene: $g_N$, $\mathbf n$ | 1.4.1 | [`penalty_contact_rigid.py:52-55`](../../src_FEM/contact/penalty_contact_rigid.py#L52-L55) |
| Starrer Kreis: $g_N$, $\mathbf n$, $\partial\mathbf n/\partial\mathbf x$, Halbkreis | 1.4.1/2.6 | [`penalty_contact_rigid.py:57-70`](../../src_FEM/contact/penalty_contact_rigid.py#L57-L70) |
| $\mathbf f_A=-\epsilon_N g_N\mathbf n$ | 2.6 | [`penalty_contact_rigid.py:105`](../../src_FEM/contact/penalty_contact_rigid.py#L105) |
| $\mathbf K_{AA}$ | 2.6 | [`penalty_contact_rigid.py:107-110`](../../src_FEM/contact/penalty_contact_rigid.py#L107-L110) |
| Reibung starr: Ankerpunkt, Aufruf, Historie | 2.8b | [`penalty_contact_rigid.py:112-130`](../../src_FEM/contact/penalty_contact_rigid.py#L112-L130) |
| NTS-Kinematik $l,\mathbf a,\mathbf n,\xi,g_N$ | 2.7 | [`penalty_contact_nts.py:46`](../../src_FEM/contact/penalty_contact_nts.py#L46) |
| Vektoren $\mathbf N,\mathbf T,\mathbf N_0$ | 2.7 | [`penalty_contact_nts.py:61-63`](../../src_FEM/contact/penalty_contact_nts.py#L61-L63) |
| $\mathbf f^c$, $\mathbf K^c$ | 2.7 | [`penalty_contact_nts.py:65-67`](../../src_FEM/contact/penalty_contact_nts.py#L65-L67) |
| Kontaktsuche (Brute-Force, kleinstes $\lvert g_N\rvert$) | 2.7 | [`penalty_contact_nts.py:100-108`](../../src_FEM/contact/penalty_contact_nts.py#L100-L108) |
| Einsortieren in $\mathbf f^{cont}$, $\mathbf K$ | 2.7 | [`penalty_contact_nts.py:115-121`](../../src_FEM/contact/penalty_contact_nts.py#L115-L121) |
| Reibung NTS: Aufruf, Historie | 2.8a | [`penalty_contact_nts.py:123-136`](../../src_FEM/contact/penalty_contact_nts.py#L123-L136) |
| Ankerpunkt $\xi_0$ (neu, Segmentwechsel) | 2.8a | [`penalty_contact_nts.py:145`](../../src_FEM/contact/penalty_contact_nts.py#L145) |
| Steuerparameter `ALPHA_MIN`, `TANGENT` | 2.8c | [`friction.py:68-74`](../../src_FEM/contact/friction.py#L68-L74) |
| NTS: $p$, $g_T$, $\mathbf T_0$, $\partial\mathbf T_0/\partial\mathbf u_c$ | 2.8a | [`friction.py:87-99`](../../src_FEM/contact/friction.py#L87-L99) |
| NTS: Return-Mapping und Tangenten | 2.8a | [`friction.py:101-115`](../../src_FEM/contact/friction.py#L101-L115) |
| NTS: neuer Ankerpunkt, Schrittweitendaten | 2.8a/c | [`friction.py:117-125`](../../src_FEM/contact/friction.py#L117-L125) |
| Starr: $\mathbf P$, $\mathbf g_T$, $\mathbf G$ | 2.8b | [`friction.py:135-142`](../../src_FEM/contact/friction.py#L135-L142) |
| Starr: Return-Mapping und Tangenten | 2.8b | [`friction.py:144-160`](../../src_FEM/contact/friction.py#L144-L160) |
| Übernahme der Ankerpunkte nach Konvergenz | 1.4.2 | [`friction.py:170`](../../src_FEM/contact/friction.py#L170) `friction_commit` |
| Schrittweite $\alpha$ | 2.8c | [`friction.py:180-187`](../../src_FEM/contact/friction.py#L180-L187) |

#### Zwangsbedingungen

| Gleichung | Abschnitt | Position |
|---|---|---|
| Ansatzfunktionen Linie / Viereck der Master-Facetten | 2.9a | [`tie_constraint.py:66`](../../src_FEM/main/tie_constraint.py#L66), [`:71`](../../src_FEM/main/tie_constraint.py#L71) |
| Projektion auf Linie / Viereck (Newton) | 2.9a | [`tie_constraint.py:88`](../../src_FEM/main/tie_constraint.py#L88), [`:99`](../../src_FEM/main/tie_constraint.py#L99) |
| Integrationsregeln Mortar | 2.2 | [`tie_constraint.py:129-140`](../../src_FEM/main/tie_constraint.py#L129-L140) |
| node-to-surface: $\mathbf u_s=\sum N_a\mathbf u_a$ | 2.9a | [`tie_constraint.py:182`](../../src_FEM/main/tie_constraint.py#L182) |
| Mortar Linie: $\mathbf D_e$, $\mathbf M_e$ | 2.9a | [`tie_constraint.py:212`](../../src_FEM/main/tie_constraint.py#L212) |
| Mortar Fläche: Clipping, Triangulierung, $\mathbf D_e$, $\mathbf M_e$ | 2.9a | [`tie_constraint.py:238`](../../src_FEM/main/tie_constraint.py#L238), Clipping [`:149`](../../src_FEM/main/tie_constraint.py#L149) |
| Assemblierung $\mathbf D,\mathbf M$, $\mathbf C=\mathbf D^{-1}\mathbf M$ | 2.9a | [`tie_constraint.py:282-334`](../../src_FEM/main/tie_constraint.py#L282-L334) (Lösung Z. 327) |
| Tie-Vorverarbeitung (Toleranz, Slave-Auswahl, Liste der Bedingungen) | 2.9a | [`tie_constraint.py:340`](../../src_FEM/main/tie_constraint.py#L340) |
| Matrix $\mathbf A$, Regeln für Dirichlet-Konflikte | 2.9c | [`tie_constraint.py:458-504`](../../src_FEM/main/tie_constraint.py#L458-L504) |
| Auflösen von Ketten $\mathbf T\leftarrow\mathbf A\mathbf T$ | 2.9c | [`tie_constraint.py:510-517`](../../src_FEM/main/tie_constraint.py#L510-L517) |
| $\mathbf T$, $\mathbf T_F$, $\mathbf T_s$ | 2.9c | [`tie_constraint.py:523-535`](../../src_FEM/main/tie_constraint.py#L523-L535) |
| Reaktionskräfte $-(\mathbf T^T\mathbf R)_D$ | 2.9c | [`tie_constraint.py:543`](../../src_FEM/main/tie_constraint.py#L543) |
| $\mathbf u_s=\mathbf T_s\mathbf u_I$ | 2.9c | [`tie_constraint.py:553`](../../src_FEM/main/tie_constraint.py#L553) |
| Zwangskräfte | 2.9c | [`tie_constraint.py:563`](../../src_FEM/main/tie_constraint.py#L563) |
| Kreuzproduktmatrix $[\mathbf r]_\times$ | 2.9b | [`coupling_constraint.py:78`](../../src_FEM/main/coupling_constraint.py#L78) |
| Rotationsfreiheitsgrade der Referenzknoten | 2.4 | [`coupling_constraint.py:88`](../../src_FEM/main/coupling_constraint.py#L88) |
| Einzugsflächen $A_i$, Gewichtsfunktion $f$ | 2.9b | [`coupling_constraint.py:127`](../../src_FEM/main/coupling_constraint.py#L127), [`:145`](../../src_FEM/main/coupling_constraint.py#L145) |
| RBE2: $\mathbf u_i=\mathbf u_R-[\mathbf r_i]_\times\boldsymbol\theta_R$ | 1.6/2.9b | [`coupling_constraint.py:248`](../../src_FEM/main/coupling_constraint.py#L248) |
| RBE3: $\mathbf X_c$, $\mathbf J$, $\mathbf J^{-1}$, $\mathbf G_i$ | 1.6/2.9b | [`coupling_constraint.py:271-296`](../../src_FEM/main/coupling_constraint.py#L271-L296) |
| RBE3: $\mathbf u_R$, $\boldsymbol\theta_R$ als Bedingungen | 2.9b | [`coupling_constraint.py:304-325`](../../src_FEM/main/coupling_constraint.py#L304-L325) |

### 3.4 Wichtige Datenstrukturen

* `elements[e]` (`get_input.py`): `mat` (Material: `Element_type`,
  `Parameter=[E, nu]` bzw. `[E, A]`), `cn` (Knoten), `edof` (`[ndf][nen]`
  globale Freiheitsgrade), `Xe` (`[ndm][nen]` Koordinaten), `statVar`,
  `statVar0` (aktuelle / konvergierte Zustandsvariablen; 2D/3D: 9
  Spannungskomponenten + Volumen).
* `u` (`FEM.py`): `[nall, 2]`, Spalte 0 aktuelle Iteration, Spalte 1
  letztes konvergiertes Inkrement (für Reib-Ankerpunkte neuer Kontakte).
* `contact` (`get_input.py:134`): `penalty`, `slave_nodes`, `type`
  (`plane`, `circle`, `nts`), Geometrie (`X_R`, `normal`, `radius`, `half`,
  `u_R`, `master_segments`), Reibung (`mu`, `eps_T`, `hist`, `hist_trial`,
  `slipdir`, `lambda_n`) und Ausgabe (`gap`, `nactive`, `state`, `tforce`,
  `fcont`).
* `tie` (`tie_constraint.py:523`): `T`, `TF`, `Ts`, `slaveDofs`,
  `indepDofs`, `freeIndepDofs`, `tieDofs`.

### 3.5 Erweiterung um ein neues Element / Material

1. Neue Elementroutine mit derselben Signatur wie
   `element_linear_elastic(e,ndm,ndf,nen,nqp,nst,mat,b_vec,Xe,ue,statVar,statVar0)`
   anlegen; sie muss `(fvole, fdyne, finte, Ke)` mit der Vorzeichenkonvention
   `finte = -∫ Bᵀσ dV` und `Ke = -∂finte/∂u` zurückgeben.
2. In [`assembly.py:37-52`](../../src_FEM/main/assembly.py#L37-L52) einen
   neuen `Element_type` verzweigen.
3. In [`read_inp.py:127`](../../src_FEM/main/read_inp.py#L127) den Elementtyp
   bzw. die Materialparameter registrieren.
4. Für inelastisches Material die Geschichtsvariablen in `statVar` ablegen
   und aus `statVar0` lesen; die Übernahme nach Konvergenz erfolgt bereits
   in [`FEM.py:228-229`](../../FEM.py#L228-L229).

### 3.6 Hinweise und Einschränkungen

* Theorie kleiner Verzerrungen, nur Hooke-Material, eine Elementart und ein
  Step pro Modell; Statik (`fdyn = 0`).
* Kontakt: Penalty-Verfahren (Durchdringung $\sim p_N/\epsilon_N$),
  Knoten-zu-Segment nur 2D mit linearen Segmenten, Brute-Force-Suche,
  keine Selbstkontakte; zweiseitiger Kontakt kann sperren (Warnung).
* Dichte Matrizen: Speicher und Rechenzeit wachsen mit $n^2$ bzw. $n^3$.
* Die Volumenkraft `*DLOAD` wird nicht mit der Lastkurve skaliert.
* In `shape_function` und den Elementroutinen wird der Ansatzfunktionsindex
  als `aa + nqp*q` gebildet. Das ist korrekt, solange `nqp == nen` oder
  `nqp == 1` gilt (alle vorhandenen Elementtypen); bei einer anderen
  Kombination (z. B. 9 Gaußpunkte bei 4 Knoten) müsste der Index
  `aa + nen*q` lauten.

### Literatur

* P. Wriggers: *Computational Contact Mechanics*, Springer, 2006.
* T. J. R. Hughes: *The Finite Element Method*, Dover, 2000.
* J. C. Simo, T. J. R. Hughes: *Computational Inelasticity*, Springer, 1998
  (Return-Mapping).
* B. I. Wohlmuth: *Discretization Methods and Iterative Solvers Based on
  Domain Decomposition*, Springer, 2001 (Mortar-Methoden).
