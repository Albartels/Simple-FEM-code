# Simple-FEM-code – Theory and Code Documentation

This document describes the mechanical governing equations of the program,
their finite element discretization and the places in the code where the
individual equations are implemented. It consists of three parts:

1. [Continuum mechanics with contact](#1-continuum-mechanics-with-contact)
2. [FE discretization and assembly](#2-fe-discretization-and-assembly)
3. [Positions in the code](#3-positions-in-the-code)

The same content is available as LaTeX/PDF:
[`documentation.pdf`](documentation.pdf) (source: `documentation.tex` and
`sections/*.tex`). The formulas are written in LaTeX notation, which GitHub
renders directly. Line numbers refer to the state of the repository at the
time this document was written.

---

## Notation

| Symbol | Meaning | Name in the code |
|---|---|---|
| $\mathbf X$, $\mathbf x = \mathbf X + \mathbf u$ | reference / current coordinates | `X1`, `Xe`, `x` |
| $\mathbf u$ | displacement | `u[:,0]` (current), `u[:,1]` (last converged increment) |
| $\boldsymbol\varepsilon$, $\boldsymbol\sigma$ | strain and stress tensor | `eps`, `sig` |
| $\mathbb C$ | fourth-order elasticity tensor | `EE` |
| $\lambda,\ \mu$ | Lamé constants | `lambda1`, `mu1` |
| $N_A$, $\nabla N_A$ | shape function of node $A$ and its gradient | `shp`, `G` |
| $\xi$ | local (isoparametric or convective) coordinate | `q`, `xi` |
| $\mathbf J$ | Jacobian matrix $\partial\mathbf X/\partial\boldsymbol\xi$ | `Jac` |
| $g_N$, $g_T$ | normal / tangential gap | `g`, `gN`, `gT` |
| $\mathbf n$, $\mathbf a$ | unit normal / tangent of the master surface | `n`, `a` |
| $\epsilon_N$, $\epsilon_T$ | normal / tangential penalty parameter | `eps`/`contact.penalty`, `eps_T` |
| $\mu_f$ | Coulomb friction coefficient | `contact.mu` |
| $\mathbf R$ | residual (out-of-balance force) | `rsd` |
| $\mathbf K = -\partial\mathbf R/\partial\mathbf u$ | tangent stiffness | `K` |
| $\mathbf T$ | transformation of the constraints $\mathbf u = \mathbf T\,\mathbf u_I$ | `tie.T`, `tie.TF` |
| `ndm`, `ndf`, `nen`, `nqp`, `nnp`, `nel`, `nst` | spatial dimension, dofs per node, nodes per element, Gauss points per element, number of nodes, number of elements, state variables per element | |

Indices: $A,B$ nodes, $i,j,k,l$ spatial directions; repeated spatial indices
are summed.

---

## 1. Continuum mechanics with contact

### 1.1 Kinematics (geometrically linear theory)

The code uses small strain theory. The linearized strain tensor is the
symmetric part of the displacement gradient:

```math
\boldsymbol\varepsilon = \operatorname{sym}(\nabla\mathbf u)
= \tfrac12\left(\nabla\mathbf u + \nabla\mathbf u^{T}\right),
\qquad
\varepsilon_{ij} = \tfrac12\left(u_{i,j}+u_{j,i}\right).
```

Special cases:

* **Plane strain (2D, CPE4):** $\varepsilon_{i3}=0$. Internally, $3\times3$
  tensors are always used (`tdm=3`); the out-of-plane components stay zero.
  The stress $\sigma_{33}=\lambda\,\mathrm{tr}\,\boldsymbol\varepsilon$ follows
  automatically and is written to the output.
* **Truss (1D, T1D2):** $\varepsilon = \mathrm du/\mathrm dX$.

**Exception: contact.** The contact kinematics (gap, normal, projection) is
evaluated in the *current configuration* $\mathbf x = \mathbf X + \mathbf u$.
The overall problem is therefore nonlinear – even for linear elastic material
(contact status, rotation of the master segments, friction) – and is solved
with Newton's method.

### 1.2 Equilibrium and boundary conditions (strong form)

Find the displacement field $\mathbf u$ in the domain $\Omega$ such that

```math
\operatorname{div}\boldsymbol\sigma + \mathbf b = \mathbf 0 \quad\text{in } \Omega,
\qquad
\mathbf u = \bar{\mathbf u}\ \text{on } \Gamma_u,
\qquad
\boldsymbol\sigma\,\mathbf n = \bar{\mathbf t}\ \text{on } \Gamma_t,
```

together with the contact conditions on the contact surface $\Gamma_c$
(Section 1.4) and the constraints (Section 1.6). The analysis is quasi-static:
the dynamic force vector `fdyn` is provided in the code but is identically
zero.

The loading is controlled by a load factor $\lambda(t)$ (piecewise linear load
curve, `*AMPLITUDE`, constant outside the defined range):

```math
\bar{\mathbf u}(t) = \lambda(t)\,\hat{\mathbf u},
\qquad
\bar{\mathbf F}(t) = \lambda(t)\,\hat{\mathbf F},
\qquad
\mathbf u_R(t) = \lambda(t)\,\hat{\mathbf u}_R \ \ (\text{rigid body}).
```

The body force $\mathbf b$ (`*DLOAD`) is **not** scaled with $\lambda(t)$; it
acts fully in every increment.

### 1.3 Material law: Hooke (isotropic, linear elastic)

From the strain energy density

```math
\psi(\boldsymbol\varepsilon) = \mu\,\boldsymbol\varepsilon:\boldsymbol\varepsilon
+ \tfrac12\lambda\,(\operatorname{tr}\boldsymbol\varepsilon)^2
```

follow the stress and the material tangent

```math
\boldsymbol\sigma = \frac{\partial\psi}{\partial\boldsymbol\varepsilon}
= 2\mu\,\boldsymbol\varepsilon + \lambda\,\operatorname{tr}(\boldsymbol\varepsilon)\,\mathbf I,
\qquad
\mathbb C_{ijkl} = \frac{\partial\sigma_{ij}}{\partial\varepsilon_{kl}}
= \mu\left(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk}\right) + \lambda\,\delta_{ij}\delta_{kl},
```

with the Lamé constants from Young's modulus $E$ and Poisson's ratio $\nu$:

```math
\mu = \frac{E}{2(1+\nu)},\qquad
\lambda = \frac{E\,\nu}{(1+\nu)(1-2\nu)}.
```

For the truss (T1D2), $\sigma = E\,\varepsilon$ with the cross section area
$A$ from `*SOLID SECTION`.

### 1.4 Contact mechanics

#### 1.4.1 Normal contact: Signorini conditions and penalty regularization

For a point of the slave surface, the normal gap $g_N$ to the master surface
is defined ($g_N<0$: penetration). With the contact pressure $p_N$, the
Kuhn-Tucker (Signorini) conditions read

```math
g_N \ge 0,\qquad p_N \ge 0,\qquad p_N\,g_N = 0 .
```

Instead of enforcing the inequality exactly, a small penetration is allowed
and penalized:

```math
\Pi_c = \tfrac12\,\epsilon_N \sum \langle -g_N\rangle^2,
\qquad
p_N = \epsilon_N\,\langle -g_N\rangle,
\qquad
\langle x\rangle = \max(x,0).
```

For $\epsilon_N\to\infty$ the solution converges to the Signorini solution;
the remaining penetration is $|g_N| = p_N/\epsilon_N$.

Implemented master geometries:

| Type | Gap $g_N$ | Normal $\mathbf n$ |
|---|---|---|
| rigid plane (1D point, 2D line, 3D plane) | $(\mathbf x-\mathbf X_R(t))\cdot\mathbf n$ | constant, given |
| rigid circle/sphere, center $\mathbf c(t)$, radius $R$ | $\lVert\mathbf x-\mathbf c\rVert - R$ | $(\mathbf x-\mathbf c)/\lVert\mathbf x-\mathbf c\rVert$ |
| deformable body (2D, node-to-segment) | $(\mathbf x_s-\mathbf x_1)\cdot\mathbf n$ | $\mathbf n = (a_2,-a_1)$, $\mathbf a$ segment tangent |

The rigid body is translated by $\mathbf X_R(t)=\mathbf X_R+\lambda(t)\hat{\mathbf u}_R$.
For the circle, the contact surface can be restricted to a half circle
$(\mathbf x-\mathbf c)\cdot\mathbf d\ge 0$.

#### 1.4.2 Tangential contact: Coulomb friction

With the tangential traction $\mathbf t_T$ and the slip rate
$\dot{\mathbf g}_T^{s}$, Coulomb's law reads

```math
f(\mathbf t_T,p_N) = \lVert\mathbf t_T\rVert - \mu_f\,p_N \le 0,\qquad
\dot{\mathbf g}_T^{s} = \dot\gamma\,\frac{\mathbf t_T}{\lVert\mathbf t_T\rVert},\qquad
\dot\gamma\ge 0,\qquad \dot\gamma\,f = 0 .
```

**Penalty regularization (analogy to elasto-plasticity).** The tangential gap
is split additively into an elastic (stick) and a plastic (slip) part,
$\mathbf g_T = \mathbf g_T^{e}+\mathbf g_T^{s}$, with
$\mathbf t_T = \epsilon_T\,\mathbf g_T^{e}$. In practice, an **anchor point**
(stick point) on the master surface is stored for every contact node;
$\mathbf g_T$ is the tangential distance of the slave node to its anchor
point. Implicit Euler scheme (return mapping):

```math
\mathbf t^{tr} = \epsilon_T\,\mathbf g_T,\qquad
f^{tr} = \lVert\mathbf t^{tr}\rVert - \mu_f\,p_N
\quad\Rightarrow\quad
\mathbf t_T =
\begin{cases}
\mathbf t^{tr} & f^{tr}\le 0 \quad\text{(stick)}\\[2pt]
\mu_f\,p_N\,\dfrac{\mathbf t^{tr}}{\lVert\mathbf t^{tr}\rVert} & f^{tr}>0 \quad\text{(slip)}
\end{cases}
```

During slip, the anchor point is moved such that
$\epsilon_T\,\mathbf g_T = \mathbf t_T$. The anchor point is a **history
variable**: it is only updated after convergence of an increment. Friction is
path dependent; the solution depends on the load incrementation.

### 1.5 Weak form (principle of virtual displacements)

With the test function $\delta\mathbf u$ ($\delta\mathbf u=\mathbf 0$ on $\Gamma_u$):

```math
G(\mathbf u,\delta\mathbf u)=
\underbrace{\int_\Omega \boldsymbol\sigma:\delta\boldsymbol\varepsilon\,\mathrm dV}_{\text{internal work}}
-\underbrace{\int_\Omega \mathbf b\cdot\delta\mathbf u\,\mathrm dV}_{\text{body force}}
-\underbrace{\sum \bar{\mathbf F}\cdot\delta\mathbf u}_{\text{nodal loads}}
+\underbrace{\sum_{\text{active}} \epsilon_N\,g_N\,\delta g_N}_{\text{normal contact}}
+\underbrace{\sum_{\text{active}} \mathbf t_T\cdot\delta\mathbf g_T}_{\text{friction}}
= 0 .
```

In the frictionless case this is the first variation of the total potential

```math
\Pi(\mathbf u) = \int_\Omega \psi(\boldsymbol\varepsilon)\,\mathrm dV
- \int_\Omega \mathbf b\cdot\mathbf u\,\mathrm dV - \sum\bar{\mathbf F}\cdot\mathbf u + \Pi_c .
```

Friction has no potential (non-conservative); the tangent is therefore
non-symmetric during slip.

The linearization $\Delta G$ in direction $\Delta\mathbf u$ gives the tangent
stiffness for Newton's method (Section 2.5). For contact,

```math
\Delta(\epsilon_N g_N\,\delta g_N) = \epsilon_N\,\delta g_N\,\Delta g_N + \epsilon_N\,g_N\,\Delta\delta g_N ,
```

where the second term contains the change of the normal (circle, rotating
master segment).

### 1.6 Linear constraints: tie and couplings

All constraints have the form

```math
\mathbf u_s = \mathbf C\,\mathbf u_m \qquad (\text{dependent} = \text{coefficients}\times\text{independent dofs}).
```

* **Tie** (rigidly connecting independently meshed parts, as `*TIE` in
  Abaqus): displacement continuity $\mathbf u^{(s)} = \mathbf u^{(m)}$ on the
  interface, either point-wise (node-to-surface) or in an integral sense
  (surface-to-surface, mortar):
  ```math
  \int_{\Gamma_c} \delta\boldsymbol\lambda\cdot\left(\mathbf u^{(s)}-\mathbf u^{(m)}\right)\mathrm dA = 0 .
  ```
* **Kinematic coupling (RBE2):** the coupling nodes follow the linearized
  rigid body motion of a reference node $R$ with displacement $\mathbf u_R$
  and small rotation $\boldsymbol\theta_R$:
  ```math
  \mathbf u_i = \mathbf u_R + \boldsymbol\theta_R\times(\mathbf X_i-\mathbf X_R).
  ```
* **Distributing coupling (RBE3):** the reference node moves with the weighted
  average of the coupling nodes (weights $w_i$, $\sum w_i=1$, center
  $\mathbf X_c=\sum w_i\mathbf X_i$, $\mathbf r_i=\mathbf X_i-\mathbf X_c$):
  ```math
  \boldsymbol\theta_R = \mathbf J^{-1}\sum_i w_i\,\mathbf r_i\times\mathbf u_i,\qquad
  \mathbf J = \sum_i w_i\left(\lVert\mathbf r_i\rVert^2\mathbf I-\mathbf r_i\otimes\mathbf r_i\right),
  ```
  ```math
  \mathbf u_R = \sum_i w_i\,\mathbf u_i + \boldsymbol\theta_R\times(\mathbf X_R-\mathbf X_c).
  ```
  $\boldsymbol\theta_R$ is the rotation of the rigid body motion which best
  approximates the nodal displacements in a weighted least squares sense.
  Forces and moments at the reference node are distributed statically
  equivalent ($\mathbf C^T$); no additional stiffness is introduced.

The constraints are fulfilled exactly by eliminating the dependent dofs (no
Lagrange multipliers, no penalty), see Section 2.9.

---

## 2. FE discretization and assembly

### 2.1 Isoparametric concept and shape functions

Geometry and displacements are interpolated with the same shape functions:

```math
\mathbf X(\boldsymbol\xi) = \sum_{A=1}^{n_{en}} N_A(\boldsymbol\xi)\,\mathbf X_A,
\qquad
\mathbf u^h(\boldsymbol\xi) = \sum_{A=1}^{n_{en}} N_A(\boldsymbol\xi)\,\mathbf u_A,
\qquad \boldsymbol\xi\in[-1,1]^{n_{dm}} .
```

| Element type | `ndm` | `nen` | Shape functions $N_A$ | `nqp` |
|---|---|---|---|---|
| T1D2 (truss) | 1 | 2 | $\tfrac12(1\pm\xi)$ | 1 |
| CPE4 (plane strain) | 2 | 4 | $\tfrac14(1+\xi_A\xi)(1+\eta_A\eta)$ | 4 ($2\times2$) |
| C3D8 (hexahedron) | 3 | 8 | $\tfrac18(1+\xi_A\xi)(1+\eta_A\eta)(1+\zeta_A\zeta)$ | 8 ($2\times2\times2$) |

Node order in the parent element: counter-clockwise
$(-1,-1),(1,-1),(1,1),(-1,1)$; for the hexahedron first the bottom
($\zeta=-1$), then the top face.

**Jacobian and gradients:**

```math
J_{ij} = \frac{\partial X_i}{\partial\xi_j} = \sum_A X_{iA}\,\frac{\partial N_A}{\partial\xi_j},
\qquad
\frac{\partial N_A}{\partial X_j} = \frac{\partial N_A}{\partial\xi_k}\,\left(J^{-1}\right)_{kj},
\qquad
\mathrm dV = \det\mathbf J\;\mathrm d\xi .
```

For $\det\mathbf J\le 0$ (distorted element) the program stops.

**Displacement gradient and strain at a Gauss point:**

```math
(\nabla\mathbf u^h)_{ij} = \sum_A u_{iA}\,\frac{\partial N_A}{\partial X_j},
\qquad
\boldsymbol\varepsilon^h = \operatorname{sym}(\nabla\mathbf u^h).
```

### 2.2 Numerical integration (Gauss-Legendre)

```math
\int_{\Omega_e} f\,\mathrm dV \approx \sum_{q=1}^{n_{qp}} f(\boldsymbol\xi_q)\,\det\mathbf J(\boldsymbol\xi_q)\,w_q
```

* 1D: 1 point, $\xi=0$, $w=2$ (exact for the linear element).
* 2D: $2\times2$ points $(\pm1/\sqrt3,\pm1/\sqrt3)$, $w=1$ (full integration).
* 3D: $2\times2\times2$ points, $w=1$.
* 2D with `nqp=1` (origin, $w=4$) is available but not used by any element
  type.

Higher-order rules are used for the mortar integration of the ties (3-point
Gauss rule on lines, 7-point rule on triangles, exact up to degree 5).

### 2.3 Element vectors and element stiffness

Inserting the interpolation into the weak form gives for every element (sign
convention of the code: the internal force is stored with a **negative**
sign):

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

For the truss (T1D2): $\mathrm dV = A\,\mathrm dX$,
$f^{int}_{e,A} = -\int\sigma\,N_{A,X}\,A\,\mathrm dX$,
$K_{e,AB}=\int N_{A,X}\,E\,N_{B,X}\,A\,\mathrm dX$.

In addition, the element stores the volume-averaged stress and the element
volume in the state variables `statVar` (for the output):

```math
\bar{\boldsymbol\sigma}_e = \frac{1}{V_e}\sum_q \boldsymbol\sigma(\boldsymbol\xi_q)\,\mathrm dV_q,
\qquad V_e = \sum_q \mathrm dV_q .
```

Local dof order: $[u_{1,1},u_{1,2},\dots,u_{2,1},\dots]$, i.e. index
`aa*ndm + i` for node `aa`, direction `i`.

### 2.4 Assembly

Global dof (0-based) of node $A$ (1-based) in direction $i$:

```math
\text{gdof}(A,i) = (A-1)\cdot n_{df} + (i-1).
```

The incidence (`elements[e].edof`) maps local to global dofs. The assembly is
the sum over all elements

```math
\mathbf f^{int} = \mathop{\mathsf A}_{e=1}^{n_{el}} \mathbf f^{int}_e,\qquad
\mathbf f^{vol} = \mathop{\mathsf A}_{e=1}^{n_{el}} \mathbf f^{vol}_e,\qquad
\mathbf K = \mathop{\mathsf A}_{e=1}^{n_{el}} \mathbf K_e ,
```

in the code simply `fint[gdof] += finte` and `K[np.ix_(gdof,gdof)] += Ke`.
The contact elements are added to the same global quantities `fcont` and `K`
after the element loop. The matrices are dense (`numpy`), which is sufficient
for the small test examples.

Rotational dofs of coupling reference nodes are appended at the **end** of the
global vector (index $\ge n_{df}\,n_{np}$), since the continuum elements have
no rotations.

### 2.5 Residual, Newton-Raphson method and load increments

**Residual** and **tangent**:

```math
\mathbf R(\mathbf u) = \mathbf f^{int}(\mathbf u) + \mathbf f^{vol} + \mathbf f^{sur}(t) + \mathbf f^{dyn} + \mathbf f^{cont}(\mathbf u),
\qquad
\mathbf K = -\frac{\partial\mathbf R}{\partial\mathbf u}
= \mathbf K^{mat} + \mathbf K^{cont} .
```

(`fint` is already negative, `fsur` are the nodal loads `*CLOAD`.)

**Load steps:** $t_n = n\,\Delta t$, $n=1,\dots,\min(\text{maxstep}, t_{end}/\Delta t)$.
At the beginning of every increment:

1. $\lambda_n=\lambda(t_n)$ from the load curve,
2. $\mathbf f^{sur}=\lambda_n\hat{\mathbf F}$, $\mathbf u_D=\lambda_n\hat{\mathbf u}$ (Dirichlet values are set directly),
3. set the dependent dofs consistently: $\mathbf u_s=\mathbf C\mathbf u_m$.

**Newton iteration** (until $\lVert\mathbf R_F\rVert_2\le$ `tol` or `maxiter`):

```math
\mathbf K_{FF}^{(k)}\,\Delta\mathbf u_F = \mathbf R_F^{(k)},
\qquad
\mathbf u_F^{(k+1)} = \mathbf u_F^{(k)} + \alpha\,\Delta\mathbf u_F ,
```

with $F$ = free dofs (all dofs without Dirichlet condition). The Dirichlet
dofs are removed from the system of equations, since their values are already
set at the beginning of the increment. Without contact, the problem is linear
and converges in one iteration. The step length is $\alpha=1$, except with
friction (Section 2.8).

After convergence: $\mathbf u_n \leftarrow \mathbf u$ (`u[:,1]=u[:,0]`); state
variables and friction anchor points are committed.

**Reaction forces** at the Dirichlet dofs:

```math
\mathbf f^{reac}_D = -\mathbf R_D = -\left(\mathbf f^{int}+\mathbf f^{vol}+\mathbf f^{sur}+\mathbf f^{dyn}+\mathbf f^{cont}\right)_D .
```

The system of equations is solved with `numpy.linalg.solve`; beforehand it is
checked whether dofs without stiffness exist (e.g. unconnected nodes or
rotations that are not coupled) and whether the system is singular (rigid
body motion).

### 2.6 Penalty contact with a rigid body

For every slave node $A$ with $\mathbf x_A=\mathbf X_A+\mathbf u_A$ and
$g_N<0$ (active), $\Pi_c=\tfrac12\epsilon_N g_N^2$ gives

```math
\mathbf f^{cont}_A = -\epsilon_N\,g_N\,\mathbf n,
\qquad
\mathbf K^{cont}_{AA} = \epsilon_N\left(\mathbf n\otimes\mathbf n + g_N\,\frac{\partial\mathbf n}{\partial\mathbf x}\right).
```

* Plane: $\partial\mathbf n/\partial\mathbf x = \mathbf 0$, hence $\mathbf K_{AA}=\epsilon_N\,\mathbf n\otimes\mathbf n$.
* Circle/sphere with $d=\lVert\mathbf x-\mathbf c\rVert$:
  ```math
  \frac{\partial\mathbf n}{\partial\mathbf x} = \frac{1}{d}\left(\mathbf I-\mathbf n\otimes\mathbf n\right),
  \qquad
  \mathbf K_{AA} = \epsilon_N\left(\mathbf n\otimes\mathbf n + \frac{g_N}{d}\left(\mathbf I-\mathbf n\otimes\mathbf n\right)\right).
  ```

The contribution only couples the dofs of the slave node itself; the rigid
body has no unknowns, its motion is prescribed.

### 2.7 Node-to-segment contact between deformable bodies (2D)

**Kinematics.** Slave node $\mathbf x_s$, linear master segment
$\mathbf x_1\to\mathbf x_2$ (current configuration):

```math
l = \lVert\mathbf x_2-\mathbf x_1\rVert,\quad
\mathbf a = \frac{\mathbf x_2-\mathbf x_1}{l},\quad
\mathbf n = (a_2,\,-a_1),\quad
\xi = \frac{(\mathbf x_s-\mathbf x_1)\cdot\mathbf a}{l},\quad
g_N = (\mathbf x_s-\mathbf x_1)\cdot\mathbf n .
```

The master segments must be ordered counter-clockwise around the master body
so that $\mathbf n$ points outwards. Contact is active for $0\le\xi\le1$ and
$g_N<0$.

**Search:** For every slave node all segments are checked (brute force); the
segment with a valid projection $0\le\xi\le1$ and the smallest $|g_N|$ is
selected.

**Variation and linearization** (cf. Wriggers, *Computational Contact
Mechanics*). With the contact dof vector
$\mathbf u_c=[\mathbf u_s,\mathbf u_1,\mathbf u_2]$ (6 components) and

```math
\mathbf N = \begin{bmatrix}\mathbf n\\ -(1-\xi)\mathbf n\\ -\xi\,\mathbf n\end{bmatrix},\qquad
\mathbf T = \begin{bmatrix}\mathbf a\\ -(1-\xi)\mathbf a\\ -\xi\,\mathbf a\end{bmatrix},\qquad
\mathbf N_0 = \begin{bmatrix}\mathbf 0\\ -\mathbf n\\ \mathbf n\end{bmatrix}
```

it holds

```math
\delta g_N = \mathbf N\cdot\delta\mathbf u_c,
\qquad
\Delta\delta g_N = -\frac{1}{l}\left(\mathbf T\otimes\mathbf N_0+\mathbf N_0\otimes\mathbf T\right) - \frac{g_N}{l^2}\,\mathbf N_0\otimes\mathbf N_0 .
```

Contact force and consistent contact stiffness of the NTS element:

```math
\mathbf f^{c} = -\epsilon_N\,g_N\,\mathbf N,
\qquad
\mathbf K^{c} = \epsilon_N\left(\mathbf N\otimes\mathbf N - \frac{g_N}{l}\left(\mathbf T\otimes\mathbf N_0+\mathbf N_0\otimes\mathbf T\right) - \frac{g_N^2}{l^2}\,\mathbf N_0\otimes\mathbf N_0\right).
```

The last two terms describe the rotation of the master segment; they are
required for quadratic convergence of Newton's method.

**Several contact pairs** are evaluated independently and add their
contributions to $\mathbf f^{cont}$ and $\mathbf K$.

### 2.8 Friction: discrete formulation

Normal pressure $p = -\epsilon_N\,g_N>0$. The friction force acts against the
relative motion: residual $\mathbf f \mathrel{+}= -t\,\partial g_T/\partial\mathbf u$,
tangent $\mathbf K \mathrel{+}= \partial(t\,\partial g_T/\partial\mathbf u)/\partial\mathbf u$
(non-symmetric in general).

#### a) Node-to-segment (2D)

Anchor point: convective coordinate $\xi_0$ on the master segment (material
point of the master surface).

```math
g_T = (\mathbf x_s-\mathbf x_1)\cdot\mathbf a - \xi_0\,l \;=\; l\,(\xi-\xi_0),
\qquad
\delta g_T = \mathbf T_0\cdot\delta\mathbf u_c,
\qquad
\mathbf T_0 = \begin{bmatrix}\mathbf a\\ -(1-\xi_0)\mathbf a\\ -\xi_0\mathbf a\end{bmatrix} + \frac{g_N}{l}\,\mathbf N_0 .
```

With $\mathbf A_1=[\mathbf 0,-\mathbf a,\mathbf a]$
($\delta l=\mathbf A_1\cdot\delta\mathbf u_c$) and
$\mathbf B=[\mathbf n,-(1-\xi_0)\mathbf n,-\xi_0\mathbf n]$:

```math
\frac{\partial\mathbf T_0}{\partial\mathbf u_c}
= \frac1l\,\mathbf B\otimes\mathbf N_0
+ \mathbf N_0\otimes\left(\frac{\mathbf N}{l}-\frac{g_N}{l^2}\mathbf A_1\right)
- \frac{g_N}{l^2}\,\mathbf A_1\otimes\mathbf N_0 .
```

Return mapping with $t^{tr}=\epsilon_T\,g_T$:

| State | Force $t$ | Residual | Tangent |
|---|---|---|---|
| stick $\lvert t^{tr}\rvert\le\mu_f p$ | $t^{tr}$ | $-t\,\mathbf T_0$ | $\epsilon_T\,\mathbf T_0\otimes\mathbf T_0 + t\,\partial\mathbf T_0/\partial\mathbf u_c$ |
| slip | $\mu_f\,p\,s$, $s=\operatorname{sign}(t^{tr})$ | $-t\,\mathbf T_0$ | $-\mu_f\,\epsilon_N\,s\,\mathbf T_0\otimes\mathbf N + t\,\partial\mathbf T_0/\partial\mathbf u_c$ |

New anchor point: $\xi_0^{new}=\xi - t/(\epsilon_T\,l)$. If the node changes
the segment, the material anchor point of the old segment is projected onto
the new one. A new contact gets its anchor point at the position of the node
at the beginning of the increment.

#### b) Rigid plane / circle (2D, 3D)

Anchor point $\mathbf X_0$ fixed to the rigid body, current position
$\mathbf x_0=\mathbf X_0+\mathbf u_R(t)$, $\mathbf d=\mathbf x-\mathbf x_0$:

```math
\mathbf P = \mathbf I-\mathbf n\otimes\mathbf n,\quad
\mathbf C_n = \frac{\partial\mathbf n}{\partial\mathbf x},\quad
\mathbf g_T = \mathbf P\,\mathbf d,\quad
\frac{\partial\mathbf g_T}{\partial\mathbf u} = \mathbf G = \mathbf P - (\mathbf n\cdot\mathbf d)\,\mathbf C_n - \mathbf n\otimes(\mathbf C_n\mathbf d).
```

```math
\text{stick:}\quad \mathbf t=\epsilon_T\,\mathbf g_T,\quad \mathbf K=\epsilon_T\,\mathbf G;
\qquad
\text{slip:}\quad \mathbf e=\frac{\mathbf t^{tr}}{\lVert\mathbf t^{tr}\rVert},\quad \mathbf t=\mu_f p\,\mathbf e,
```

```math
\mathbf K = -\mu_f\,\epsilon_N\,\mathbf e\otimes\mathbf n + \frac{\mu_f\,p}{\lVert\mathbf t^{tr}\rVert}\,\epsilon_T\left(\mathbf I-\mathbf e\otimes\mathbf e\right)\mathbf G .
```

Residual contribution $-\mathbf t$, new anchor point
$\mathbf x_0^{new}=\mathbf x-\mathbf t/\epsilon_T$.

#### c) Stabilization of the Newton iteration

The stick/slip switch is non-smooth. Two measures change only the solution
path, not the solution:

1. **Choice of tangent** (`TANGENT='previous'`): the slip tangent (without
   tangential stiffness) is only used if the node already slipped in the same
   direction in the previous iteration; otherwise the stick tangent is used.
   The predictor (iteration 0, old contact pressure) does not count. Once the
   states no longer change, the tangent is consistent (quadratic
   convergence).
2. **Step length control:** if a slipping node would jump over its narrow
   stick region (width $2\mu_f p/\epsilon_T$) into the opposite slip
   direction, the Newton step is shortened such that the node (linearized)
   just reaches the boundary:
   ```math
   g_s + \alpha\,\Delta g_s = \frac{\mu_f\,p}{\epsilon_T}
   \;\Rightarrow\;
   \alpha = \max\!\left(\frac{g_s-\mu_f p/\epsilon_T}{-\Delta g_s},\ \alpha_{min}\right),\qquad \alpha_{min}=10^{-3}.
   ```

### 2.9 Elimination of the linear constraints (tie, RBE2, RBE3)

#### a) Coupling coefficients of the ties

* **node-to-surface:** every slave node is projected onto the master line or
  surface (line: closed form; bilinear quadrilateral: Newton iteration for
  $\min\tfrac12\lVert\mathbf x(\xi,\eta)-\mathbf p\rVert^2$),
  ```math
  \mathbf u_s = \sum_a N_a(\xi_p)\,\mathbf u_a .
  ```
* **surface-to-surface (mortar):**
  ```math
  \mathbf D\,\mathbf u_s = \mathbf M\,\mathbf u_m,\qquad
  D_{ij} = \int_{\Gamma_c} N^s_i N^s_j\,\mathrm dA,\qquad
  M_{ik} = \int_{\Gamma_c} N^s_i N^m_k\,\mathrm dA,\qquad
  \mathbf C = \mathbf D^{-1}\mathbf M .
  ```
  The integration is segment-based over the overlap of slave and master
  facets (3D: Sutherland–Hodgman clipping of the quadrilaterals in the
  auxiliary plane of the slave facet, triangulation, 7-point rule). Hence the
  formulation passes the patch test also for non-matching meshes.

`ADJUST=YES` moves the slave nodes onto the master surface; nodes outside the
position tolerance (default 5 % of the facet size) are not tied.

#### b) Coupling coefficients of the couplings

* **RBE2:** the coupling nodes are dependent,
  $\mathbf u_i = \mathbf u_R - [\mathbf r_i]_\times\,\boldsymbol\theta_R$ with
  $[\mathbf r]_\times\mathbf v=\mathbf r\times\mathbf v$.
* **RBE3:** the reference node is dependent,
  ```math
  \boldsymbol\theta_R = \sum_i \mathbf G_i\,\mathbf u_i,\quad \mathbf G_i = w_i\,\mathbf J^{-1}[\mathbf r_i]_\times,
  \qquad
  \mathbf u_R = \sum_i\left(w_i\mathbf I - [\mathbf X_R-\mathbf X_c]_\times\,\mathbf G_i\right)\mathbf u_i .
  ```
  Weights $w_i = A_i\,f(r_i/r_0)$ with tributary area $A_i$ and
  $f\in\{1,\ 1-x,\ 1-x^2,\ 1-3x^2+2x^3\}$ (UNIFORM, LINEAR, QUADRATIC, CUBIC),
  normalized afterwards. In 2D only the rotation about $z$ is used;
  $\mathbf J^{-1}$ is a pseudo-inverse, undefined rotations (all nodes on one
  line) lead to an error message.

#### c) Transformation matrix and reduced system

All constraints are written row-wise into a dependency matrix $\mathbf A$
(identity matrix, the row of a dependent dof replaced by its coefficients).
Chained constraints (a master dof is itself dependent) are resolved by
repeated multiplication $\mathbf T\leftarrow\mathbf A\,\mathbf T$ until no
column of a dependent dof is occupied any more (otherwise: cyclic → error).
Result:

```math
\mathbf u = \mathbf T\,\mathbf u_I,
\qquad
\Delta\mathbf u = \mathbf T_F\,\Delta\mathbf u_F
\quad(\mathbf T_F:\ \text{columns of the free independent dofs}).
```

Inserting into $\delta\mathbf u^T(\mathbf R - \mathbf K\Delta\mathbf u)=0$ with
$\delta\mathbf u=\mathbf T_F\,\delta\mathbf u_F$:

```math
\left(\mathbf T_F^T\,\mathbf K\,\mathbf T_F\right)\Delta\mathbf u_F = \mathbf T_F^T\,\mathbf R,
\qquad
\mathbf u \leftarrow \mathbf u + \mathbf T_F\,\Delta\mathbf u_F .
```

The convergence criterion is $\lVert\mathbf T_F^T\mathbf R\rVert_2$. After
convergence:

```math
\mathbf f^{reac}_D = -\left(\mathbf T^T\mathbf R\right)_D,
\qquad
\mathbf f^{constraint} = -\mathbf R\big|_{\text{tie/coupling dofs}}
\quad(\text{with } \mathbf T^T\mathbf f^{constraint}=\mathbf 0).
```

Rules: a Dirichlet condition on a tie slave removes the tie for this dof
(warning, as in Abaqus). On RBE2 coupling nodes or an RBE3 reference node this
is not possible (error message, Lagrange multipliers would be required). A
node can only be dependent in one constraint.

### 2.10 Overall algorithm

```
read_inp                                   input (.inp)
rotation_dofs, tie_preprocessing,          constraints: coefficients C
coupling_preprocessing
input_data                                 elements, edof, Dirichlet/Neumann dofs
tie_transformation                         T, T_F
for n = 1..nsteps:                         load increments
    lam_n = lam(t_n); f_sur = lam_n*F_hat; u_D = lam_n*u_hat; u_s = C u_m
    while ||R|| > tol:                     Newton
        assembly           -> f_int, f_vol, K            (elements)
        contact_rigid/nts  -> f_cont, K += K_cont        (+ friction)
        R = f_int + f_vol + f_sur + f_dyn + f_cont
        solve:  K_FF du_F = R_F  or  T_F^T K T_F du_F = T_F^T R
        friction: step length alpha
    u_n = u;  friction_commit;  statVar0 = statVar
    reactions, constraint forces, output (.vtu, .vtp, terminal)
```

---

## 3. Positions in the code

### 3.1 Directory structure

| File | Content |
|---|---|
| [`FEM.py`](../FEM.py) | main program: increments, Newton iteration, output |
| [`src_FEM/main/read_inp.py`](../src_FEM/main/read_inp.py) | reading the Abaqus-like `.inp` format |
| [`src_FEM/main/get_input.py`](../src_FEM/main/get_input.py) | setup of the element, material, solver and contact structures |
| [`src_FEM/main/structs.py`](../src_FEM/main/structs.py) | empty container classes (`element`, `mat_param`, `solve_param`, `contact_param`) |
| [`src_FEM/main/assembly.py`](../src_FEM/main/assembly.py) | element loop and assembly |
| [`src_FEM/main/solve.py`](../src_FEM/main/solve.py) | solution of the (reduced) linear system |
| [`src_FEM/main/tie_constraint.py`](../src_FEM/main/tie_constraint.py) | tie (NTS, mortar) and elimination of all constraints |
| [`src_FEM/main/coupling_constraint.py`](../src_FEM/main/coupling_constraint.py) | couplings RBE2/RBE3, rotational dofs |
| [`src_FEM/main/help_functions.py`](../src_FEM/main/help_functions.py) | load curve $\lambda(t)$ |
| [`src_FEM/element/ansatz_function.py`](../src_FEM/element/ansatz_function.py) | Gauss points and shape functions |
| [`src_FEM/element/element_linear_elastic.py`](../src_FEM/element/element_linear_elastic.py) | continuum element 2D/3D |
| [`src_FEM/element/element_linear_elastic_1d.py`](../src_FEM/element/element_linear_elastic_1d.py) | truss element 1D |
| [`src_FEM/element/hook_material.py`](../src_FEM/element/hook_material.py) | Hooke material |
| [`src_FEM/contact/penalty_contact_rigid.py`](../src_FEM/contact/penalty_contact_rigid.py) | contact with rigid plane / circle |
| [`src_FEM/contact/penalty_contact_nts.py`](../src_FEM/contact/penalty_contact_nts.py) | node-to-segment contact (2D) |
| [`src_FEM/contact/friction.py`](../src_FEM/contact/friction.py) | Coulomb friction, stabilization, commit |
| `src_FEM/main/output_vtk.py`, `create_unstructuredgrid_vtk.py`, `output_terminal.py`, `src_FEM/contact/output_rigid_vtk.py` | output (.vtu, .vtp, terminal) |
| `examples/`, `tests/` | example input files, pytest tests |

### 3.2 Program flow in `FEM.py`

| Step | Section | Position |
|---|---|---|
| Reading the input | – | [`FEM.py:85`](../FEM.py#L85) `read_inp` |
| Rotational dofs of the reference nodes | 2.4 | [`FEM.py:88`](../FEM.py#L88) |
| Tie coefficients (before `input_data`, nodes may be moved) | 2.9a | [`FEM.py:92`](../FEM.py#L92) |
| Coupling coefficients | 2.9b | [`FEM.py:95`](../FEM.py#L95) |
| Element and dof structures | 2.4 | [`FEM.py:97`](../FEM.py#L97) `input_data` |
| Transformation matrix $\mathbf T$ | 2.9c | [`FEM.py:107`](../FEM.py#L107) |
| Setting up the contact pairs | 1.4 | [`FEM.py:112-119`](../FEM.py#L112-L119) |
| Displacement vector `u` (current / converged) | 2.5 | [`FEM.py:132`](../FEM.py#L132) |
| Load step loop, $\lambda(t_n)$ | 2.5 | [`FEM.py:137-139`](../FEM.py#L137-L139) |
| Neumann load $\lambda\hat{\mathbf F}$, Dirichlet values $\lambda\hat{\mathbf u}$ | 1.2 | [`FEM.py:145`](../FEM.py#L145), [`FEM.py:148`](../FEM.py#L148) |
| Setting $\mathbf u_s=\mathbf C\mathbf u_m$ | 2.9c | [`FEM.py:151`](../FEM.py#L151) |
| Newton loop | 2.5 | [`FEM.py:157`](../FEM.py#L157) |
| Assembly of the elements | 2.3/2.4 | [`FEM.py:166`](../FEM.py#L166) |
| Contact contributions per pair | 2.6/2.7 | [`FEM.py:173-184`](../FEM.py#L173-L184) |
| Residual $\mathbf R$ | 2.5 | [`FEM.py:188-190`](../FEM.py#L188-L190) |
| Solution and update | 2.5/2.9c | [`FEM.py:194`](../FEM.py#L194) |
| Friction: step length $\alpha$ | 2.8c | [`FEM.py:199-204`](../FEM.py#L199-L204) |
| Commit after convergence (u, anchor points, statVar) | 2.5/2.8 | [`FEM.py:225-229`](../FEM.py#L225-L229) |
| Reaction forces | 2.5/2.9c | [`FEM.py:233-239`](../FEM.py#L233-L239) |
| Constraint forces | 2.9c | [`FEM.py:242`](../FEM.py#L242) |
| Output | – | [`FEM.py:259`](../FEM.py#L259) ff. |

### 3.3 Equations → code

#### Continuum, material, element

| Equation | Section | Position |
|---|---|---|
| Gauss points and weights | 2.2 | [`ansatz_function.py:18`](../src_FEM/element/ansatz_function.py#L18) |
| Shape functions $N_A$, $\partial N_A/\partial\xi$ (1D/2D/3D) | 2.1 | [`ansatz_function.py:65`](../src_FEM/element/ansatz_function.py#L65) (1D: l. 71, 2D: l. 81, 3D: l. 99) |
| Lamé constants $\mu,\lambda$ | 1.3 | [`hook_material.py:26-28`](../src_FEM/element/hook_material.py#L26-L28) |
| $\boldsymbol\sigma = 2\mu\boldsymbol\varepsilon+\lambda\,\mathrm{tr}\boldsymbol\varepsilon\,\mathbf I$ | 1.3 | [`hook_material.py:33`](../src_FEM/element/hook_material.py#L33) |
| $\mathbb C_{ijkl}$ | 1.3 | [`hook_material.py:34-35`](../src_FEM/element/hook_material.py#L34-L35) |
| Jacobian $\mathbf J$, $\det\mathbf J$, stop for $\det\mathbf J\le0$ | 2.1 | [`element_linear_elastic.py:54-60`](../src_FEM/element/element_linear_elastic.py#L54-L60) |
| $\mathrm dV=\det\mathbf J\,w_q$ | 2.2 | [`element_linear_elastic.py:63`](../src_FEM/element/element_linear_elastic.py#L63) |
| $\nabla N_A = \partial N_A/\partial\xi\cdot\mathbf J^{-1}$ | 2.1 | [`element_linear_elastic.py:70`](../src_FEM/element/element_linear_elastic.py#L70) |
| $\nabla\mathbf u^h$, $\boldsymbol\varepsilon^h$ | 1.1/2.1 | [`element_linear_elastic.py:73-76`](../src_FEM/element/element_linear_elastic.py#L73-L76) |
| Material call | 1.3 | [`element_linear_elastic.py:79`](../src_FEM/element/element_linear_elastic.py#L79) |
| Averaged stress, volume (`statVar`) | 2.3 | [`element_linear_elastic.py:82-89`](../src_FEM/element/element_linear_elastic.py#L82-L89) |
| $\mathbf f^{vol}_{e,A}$ | 2.3 | [`element_linear_elastic.py:95`](../src_FEM/element/element_linear_elastic.py#L95) |
| $\mathbf f^{int}_{e,A}$ | 2.3 | [`element_linear_elastic.py:96-97`](../src_FEM/element/element_linear_elastic.py#L96-L97) |
| $K_{e,AiBj}=\int N_{A,k}\mathbb C_{ikjl}N_{B,l}\mathrm dV$ (`Ke4`, `einsum`) | 2.3 | [`element_linear_elastic.py:22`](../src_FEM/element/element_linear_elastic.py#L22), [`:102-103`](../src_FEM/element/element_linear_elastic.py#L102-L103) |
| Truss: $\mathrm dV = A\,\mathrm dX$ | 2.3 | [`element_linear_elastic_1d.py:59`](../src_FEM/element/element_linear_elastic_1d.py#L59) |
| Truss: $\varepsilon$, $\sigma=E\varepsilon$ | 1.3 | [`element_linear_elastic_1d.py:72-77`](../src_FEM/element/element_linear_elastic_1d.py#L72-L77) |
| Truss: $\mathbf f^{int}_e$, $\mathbf K_e$ | 2.3 | [`element_linear_elastic_1d.py:94`](../src_FEM/element/element_linear_elastic_1d.py#L94), [`:99-100`](../src_FEM/element/element_linear_elastic_1d.py#L99-L100) |

#### Assembly and solution

| Equation | Section | Position |
|---|---|---|
| Element types (`ndm`, `nen`, `nqp`, `nst`, `Element_type`) | 2.1 | [`read_inp.py:127-131`](../src_FEM/main/read_inp.py#L127-L131) |
| Incidence `edof` = $(A-1)n_{df}+i-1$ | 2.4 | [`get_input.py:52-55`](../src_FEM/main/get_input.py#L52-L55) |
| Free / Dirichlet dofs | 2.5 | [`get_input.py:73-92`](../src_FEM/main/get_input.py#L73-L92) |
| Element loop, choice of the element routine | 2.4 | [`assembly.py:26-53`](../src_FEM/main/assembly.py#L26-L53) |
| Assembly operator $\mathsf A$ | 2.4 | [`assembly.py:57-62`](../src_FEM/main/assembly.py#L57-L62) |
| Load curve $\lambda(t)$ | 1.2 | [`help_functions.py:13`](../src_FEM/main/help_functions.py#L13) |
| $\mathbf K_{FF}\Delta\mathbf u_F=\mathbf R_F$, update | 2.5 | [`solve.py:43-69`](../src_FEM/main/solve.py#L43-L69) |
| Check for missing stiffness / singularity | 2.5 | [`solve.py:19`](../src_FEM/main/solve.py#L19) |
| $\mathbf T_F^T\mathbf K\mathbf T_F\,\Delta\mathbf u_F=\mathbf T_F^T\mathbf R$ | 2.9c | [`solve.py:72-93`](../src_FEM/main/solve.py#L72-L93) |

#### Contact and friction

| Equation | Section | Position |
|---|---|---|
| Contact parameters, checks, friction history | 1.4 | [`get_input.py:134`](../src_FEM/main/get_input.py#L134) `input_contact` |
| Rigid plane: $g_N$, $\mathbf n$ | 1.4.1 | [`penalty_contact_rigid.py:52-55`](../src_FEM/contact/penalty_contact_rigid.py#L52-L55) |
| Rigid circle: $g_N$, $\mathbf n$, $\partial\mathbf n/\partial\mathbf x$, half circle | 1.4.1/2.6 | [`penalty_contact_rigid.py:57-70`](../src_FEM/contact/penalty_contact_rigid.py#L57-L70) |
| $\mathbf f_A=-\epsilon_N g_N\mathbf n$ | 2.6 | [`penalty_contact_rigid.py:105`](../src_FEM/contact/penalty_contact_rigid.py#L105) |
| $\mathbf K_{AA}$ | 2.6 | [`penalty_contact_rigid.py:107-110`](../src_FEM/contact/penalty_contact_rigid.py#L107-L110) |
| Rigid friction: anchor point, call, history | 2.8b | [`penalty_contact_rigid.py:112-130`](../src_FEM/contact/penalty_contact_rigid.py#L112-L130) |
| NTS kinematics $l,\mathbf a,\mathbf n,\xi,g_N$ | 2.7 | [`penalty_contact_nts.py:46`](../src_FEM/contact/penalty_contact_nts.py#L46) |
| Vectors $\mathbf N,\mathbf T,\mathbf N_0$ | 2.7 | [`penalty_contact_nts.py:61-63`](../src_FEM/contact/penalty_contact_nts.py#L61-L63) |
| $\mathbf f^c$, $\mathbf K^c$ | 2.7 | [`penalty_contact_nts.py:65-67`](../src_FEM/contact/penalty_contact_nts.py#L65-L67) |
| Contact search (brute force, smallest $\lvert g_N\rvert$) | 2.7 | [`penalty_contact_nts.py:100-108`](../src_FEM/contact/penalty_contact_nts.py#L100-L108) |
| Adding to $\mathbf f^{cont}$, $\mathbf K$ | 2.7 | [`penalty_contact_nts.py:115-121`](../src_FEM/contact/penalty_contact_nts.py#L115-L121) |
| NTS friction: call, history | 2.8a | [`penalty_contact_nts.py:123-136`](../src_FEM/contact/penalty_contact_nts.py#L123-L136) |
| Anchor point $\xi_0$ (new contact, segment change) | 2.8a | [`penalty_contact_nts.py:145`](../src_FEM/contact/penalty_contact_nts.py#L145) |
| Control parameters `ALPHA_MIN`, `TANGENT` | 2.8c | [`friction.py:68-74`](../src_FEM/contact/friction.py#L68-L74) |
| NTS: $p$, $g_T$, $\mathbf T_0$, $\partial\mathbf T_0/\partial\mathbf u_c$ | 2.8a | [`friction.py:87-99`](../src_FEM/contact/friction.py#L87-L99) |
| NTS: return mapping and tangents | 2.8a | [`friction.py:101-115`](../src_FEM/contact/friction.py#L101-L115) |
| NTS: new anchor point, step length data | 2.8a/c | [`friction.py:117-125`](../src_FEM/contact/friction.py#L117-L125) |
| Rigid: $\mathbf P$, $\mathbf g_T$, $\mathbf G$ | 2.8b | [`friction.py:135-142`](../src_FEM/contact/friction.py#L135-L142) |
| Rigid: return mapping and tangents | 2.8b | [`friction.py:144-160`](../src_FEM/contact/friction.py#L144-L160) |
| Commit of the anchor points | 1.4.2 | [`friction.py:170`](../src_FEM/contact/friction.py#L170) `friction_commit` |
| Step length $\alpha$ | 2.8c | [`friction.py:180-187`](../src_FEM/contact/friction.py#L180-L187) |

#### Constraints

| Equation | Section | Position |
|---|---|---|
| Shape functions line / quadrilateral of the master facets | 2.9a | [`tie_constraint.py:66`](../src_FEM/main/tie_constraint.py#L66), [`:71`](../src_FEM/main/tie_constraint.py#L71) |
| Projection onto line / quadrilateral (Newton) | 2.9a | [`tie_constraint.py:88`](../src_FEM/main/tie_constraint.py#L88), [`:99`](../src_FEM/main/tie_constraint.py#L99) |
| Mortar integration rules | 2.2 | [`tie_constraint.py:129-140`](../src_FEM/main/tie_constraint.py#L129-L140) |
| Clipping (Sutherland–Hodgman) | 2.9a | [`tie_constraint.py:149`](../src_FEM/main/tie_constraint.py#L149) |
| node-to-surface: $\mathbf u_s=\sum N_a\mathbf u_a$ | 2.9a | [`tie_constraint.py:182`](../src_FEM/main/tie_constraint.py#L182) |
| Mortar line: $\mathbf D_e$, $\mathbf M_e$ | 2.9a | [`tie_constraint.py:212`](../src_FEM/main/tie_constraint.py#L212) |
| Mortar surface: overlap, triangulation, $\mathbf D_e$, $\mathbf M_e$ | 2.9a | [`tie_constraint.py:238`](../src_FEM/main/tie_constraint.py#L238) |
| Assembly of $\mathbf D,\mathbf M$, $\mathbf C=\mathbf D^{-1}\mathbf M$ | 2.9a | [`tie_constraint.py:282-334`](../src_FEM/main/tie_constraint.py#L282-L334) (solution l. 327) |
| Tie preprocessing (tolerance, slave selection) | 2.9a | [`tie_constraint.py:340`](../src_FEM/main/tie_constraint.py#L340) |
| Matrix $\mathbf A$, rules for Dirichlet conflicts | 2.9c | [`tie_constraint.py:458-504`](../src_FEM/main/tie_constraint.py#L458-L504) |
| Resolving chains $\mathbf T\leftarrow\mathbf A\mathbf T$ | 2.9c | [`tie_constraint.py:510-517`](../src_FEM/main/tie_constraint.py#L510-L517) |
| $\mathbf T$, $\mathbf T_F$, $\mathbf T_s$ | 2.9c | [`tie_constraint.py:523-535`](../src_FEM/main/tie_constraint.py#L523-L535) |
| Reaction forces $-(\mathbf T^T\mathbf R)_D$ | 2.9c | [`tie_constraint.py:543`](../src_FEM/main/tie_constraint.py#L543) |
| $\mathbf u_s=\mathbf T_s\mathbf u_I$ | 2.9c | [`tie_constraint.py:553`](../src_FEM/main/tie_constraint.py#L553) |
| Constraint forces | 2.9c | [`tie_constraint.py:563`](../src_FEM/main/tie_constraint.py#L563) |
| Cross product matrix $[\mathbf r]_\times$ | 2.9b | [`coupling_constraint.py:78`](../src_FEM/main/coupling_constraint.py#L78) |
| Rotational dofs of the reference nodes | 2.4 | [`coupling_constraint.py:88`](../src_FEM/main/coupling_constraint.py#L88) |
| Tributary areas $A_i$, weight function $f$ | 2.9b | [`coupling_constraint.py:127`](../src_FEM/main/coupling_constraint.py#L127), [`:145`](../src_FEM/main/coupling_constraint.py#L145) |
| RBE2: $\mathbf u_i=\mathbf u_R-[\mathbf r_i]_\times\boldsymbol\theta_R$ | 1.6/2.9b | [`coupling_constraint.py:248`](../src_FEM/main/coupling_constraint.py#L248) |
| RBE3: $\mathbf X_c$, $\mathbf J$, $\mathbf J^{-1}$, $\mathbf G_i$ | 1.6/2.9b | [`coupling_constraint.py:271-296`](../src_FEM/main/coupling_constraint.py#L271-L296) |
| RBE3: $\mathbf u_R$, $\boldsymbol\theta_R$ as constraints | 2.9b | [`coupling_constraint.py:304-325`](../src_FEM/main/coupling_constraint.py#L304-L325) |

### 3.4 Main data structures

* `elements[e]` (`get_input.py`): `mat` (material: `Element_type`,
  `Parameter=[E, nu]` or `[E, A]`), `cn` (nodes), `edof` (`[ndf][nen]` global
  dofs), `Xe` (`[ndm][nen]` coordinates), `statVar`, `statVar0` (current /
  converged state variables; 2D/3D: 9 stress components + volume).
* `u` (`FEM.py`): `[nall, 2]`, column 0 current iteration, column 1 last
  converged increment (used e.g. for the friction anchor points of new
  contacts).
* `contact` (`get_input.py:134`): `penalty`, `slave_nodes`, `type` (`plane`,
  `circle`, `nts`), geometry (`X_R`, `normal`, `radius`, `half`, `u_R`,
  `master_segments`), friction (`mu`, `eps_T`, `hist`, `hist_trial`,
  `slipdir`, `lambda_n`) and output (`gap`, `nactive`, `state`, `tforce`,
  `fcont`).
* `tie` (`tie_constraint.py:523`): `T`, `TF`, `Ts`, `slaveDofs`, `indepDofs`,
  `freeIndepDofs`, `tieDofs`.

### 3.5 Adding a new element / material

1. Create a new element routine with the same signature as
   `element_linear_elastic(e,ndm,ndf,nen,nqp,nst,mat,b_vec,Xe,ue,statVar,statVar0)`;
   it returns `(fvole, fdyne, finte, Ke)` with the sign convention
   `finte = -∫ Bᵀσ dV` and `Ke = -∂finte/∂u`.
2. Add a branch for the new `Element_type` in
   [`assembly.py:37-53`](../src_FEM/main/assembly.py#L37-L53).
3. Register the element type or material parameters in
   [`read_inp.py:127`](../src_FEM/main/read_inp.py#L127).
4. For inelastic material, store the history variables in `statVar` and read
   them from `statVar0`; the commit after convergence is already done in
   [`FEM.py:228-229`](../FEM.py#L228-L229).

### 3.6 Notes and limitations

* Small strain theory, Hooke material only, one element type and one step per
  model; statics (`fdyn = 0`).
* Contact: penalty method (penetration $\sim p_N/\epsilon_N$), node-to-segment
  only in 2D with linear segments, brute force search, no self contact;
  two-sided contact may lock (warning).
* Dense matrices: memory and computing time grow with $n^2$ and $n^3$.
* The body force `*DLOAD` is not scaled with the load curve.
* In `shape_function` and the element routines, the shape function index is
  computed as `aa + nqp*q`. This is correct as long as `nqp == nen` or
  `nqp == 1` (all existing element types); for other combinations (e.g. 9
  Gauss points with 4 nodes) the index would have to be `aa + nen*q`.

### References

* P. Wriggers: *Computational Contact Mechanics*, Springer, 2006.
* T. J. R. Hughes: *The Finite Element Method*, Dover, 2000.
* J. C. Simo, T. J. R. Hughes: *Computational Inelasticity*, Springer, 1998
  (return mapping).
* B. I. Wohlmuth: *Discretization Methods and Iterative Solvers Based on
  Domain Decomposition*, Springer, 2001 (mortar methods).
