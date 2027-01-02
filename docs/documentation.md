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
| $\hat{\boldsymbol\varepsilon}$, $\hat{\boldsymbol\sigma}$, $\hat{\mathbb C}$ | strain, stress and elasticity in Voigt notation ($6$, $6$, $6\times6$) | `B.dot(uv)`, `sig`, `DD` |
| $\mathbf B$ | strain-displacement matrix (Voigt notation) | `B` |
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

J2 plasticity with multilinear hardening (`*PLASTIC`) is described in
[`plasticity.md`](plasticity.md).

The extension by thermal expansion and heat conduction (temperature as additional
dof, first law of thermodynamics) is described in
[`thermomechanics.md`](thermomechanics.md), the combination of both with plastic
dissipation in [`thermoplasticity.md`](thermoplasticity.md). Where the plastic
dissipation and the frictional work arise and how they are assembled:
[`heat_sources.md`](heat_sources.md).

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
| T3D2 (truss or spring in 3D, see README) | 3 | 2 | $\tfrac12(1\pm\xi)$ | 1 |
| CPE4 (plane strain) | 2 | 4 | $\tfrac14(1+\xi_A\xi)(1+\eta_A\eta)$ | 4 ($2\times2$) |
| C3D8 (hexahedron) | 3 | 8 | $\tfrac18(1+\xi_A\xi)(1+\eta_A\eta)(1+\zeta_A\zeta)$ | 8 ($2\times2\times2$) |
| C3D4 (linear tetrahedron) | 3 | 4 | $L_A$ | 1 |
| C3D10 (quadratic tetrahedron) | 3 | 10 | corners $L_A(2L_A-1)$, edges $4L_AL_B$ | 4 |

Node order in the parent element: counter-clockwise
$(-1,-1),(1,-1),(1,1),(-1,1)$; for the hexahedron first the bottom
($\zeta=-1$), then the top face.

The tetrahedra use the volume coordinates $L_1=1-\xi-\eta-\zeta$, $L_2=\xi$,
$L_3=\eta$, $L_4=\zeta$ with $\xi,\eta,\zeta\ge0$ and $\xi+\eta+\zeta\le1$ (instead of
$[-1,1]^3$); the weights of the Gauss points sum up to the volume $1/6$. Mid-side
nodes of C3D10: 5=1-2, 6=2-3, 7=3-1, 8=1-4, 9=2-4, 10=3-4 (as in Abaqus and VTK).

`shape_function(ndm,nen,xi)` is the only definition of the shape functions. It
is used by the elements, the 3D contact and the ties, for one or several points
(`shp[q,a]`, `dshp[q,a,i]`) and also for complex coordinates (complex step
derivatives). Exception: the 2D node-to-segment contact uses the closed form
with $\xi\in[0,1]$.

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

#### Implementation in tensor and in Voigt notation

The element routine for CPE4, C3D8, C3D4 and C3D10 exists in two versions, which are
selected per section:

| `*SOLID SECTION` | Element routine | Material routine |
|---|---|---|
| `FORMULATION=TENSOR` (default) | `element_linear_elastic.py` | `hook_material.py` |
| `FORMULATION=VOIGT` | `element_linear_elastic_voigt.py` | `hook_material_voigt.py` |

**Tensor notation.** The code follows the index notation of the equations
above: the material routine returns $\sigma_{ij}$ ($3\times3$) and
$\mathbb C_{ijkl}$ ($3\times3\times3\times3$), and the block
$\mathbf K_{e,AB}$ is computed for every pair of nodes with one `einsum`.
This is the recommended way to develop a material model, because the
derivation can be transferred to the code term by term, without shear factors
and without an order of the components. The price is the number of Python
calls: $n_{qp}\,n_{en}^2 = 8\cdot8^2 = 512$ blocks for one C3D8 element.

**Voigt notation.** Stress and strain are symmetric and $\mathbb C$ has the
minor symmetries $\mathbb C_{ijkl}=\mathbb C_{jikl}=\mathbb C_{ijlk}$, so 6
components are sufficient. Order of the components: 11, 22, 33, 12, 23, 13.

```math
\hat{\boldsymbol\sigma} = \left[\sigma_{11},\sigma_{22},\sigma_{33},\sigma_{12},\sigma_{23},\sigma_{13}\right]^T,
\qquad
\hat{\boldsymbol\varepsilon} = \left[\varepsilon_{11},\varepsilon_{22},\varepsilon_{33},2\varepsilon_{12},2\varepsilon_{23},2\varepsilon_{13}\right]^T .
```

The factor 2 of the shear strains keeps the work product,
$\boldsymbol\sigma:\boldsymbol\varepsilon=\hat{\boldsymbol\sigma}^T\hat{\boldsymbol\varepsilon}$.
With it, the $6\times6$ matrix simply contains the tensor components,
$\hat{\mathbb C}_{IJ}=\mathbb C_{ijkl}$ with $I=(ij)$, $J=(kl)$. For Hooke's law:

```math
\hat{\mathbb C} = \begin{bmatrix}
\lambda+2\mu & \lambda & \lambda & & & \\
\lambda & \lambda+2\mu & \lambda & & & \\
\lambda & \lambda & \lambda+2\mu & & & \\
& & & \mu & & \\
& & & & \mu & \\
& & & & & \mu
\end{bmatrix},
\qquad
\mathbf B_A = \begin{bmatrix}
N_{A,1} & 0 & 0\\
0 & N_{A,2} & 0\\
0 & 0 & N_{A,3}\\
N_{A,2} & N_{A,1} & 0\\
0 & N_{A,3} & N_{A,2}\\
N_{A,3} & 0 & N_{A,1}
\end{bmatrix}.
```

With $\mathbf B=[\mathbf B_1,\dots,\mathbf B_{n_{en}}]$
($6\times n_{dm}n_{en}$) the loops over the nodes become matrix products, one
per Gauss point:

```math
\hat{\boldsymbol\varepsilon} = \mathbf B\,\mathbf u_e,
\qquad
\mathbf f^{int}_e = -\int_{\Omega_e}\mathbf B^T\hat{\boldsymbol\sigma}\,\mathrm dV,
\qquad
\mathbf K_e = \int_{\Omega_e}\mathbf B^T\,\hat{\mathbb C}\,\mathbf B\,\mathrm dV .
```

In plane strain (CPE4) $\mathbf B_A$ has two columns and the rows 33, 23 and
13 are zero; $\sigma_{33}$ still follows from $\hat{\mathbb C}$.

**Both versions give the same $\mathbf K_e$.** Writing out a block of
$\mathbf B^T\hat{\mathbb C}\mathbf B$ and using the minor symmetries gives

```math
\left(\mathbf B_A^T\,\hat{\mathbb C}\,\mathbf B_B\right)_{ij} = N_{A,k}\,\mathbb C_{ikjl}\,N_{B,l},
```

i.e. exactly the integrand of the tensor version. The forces, the stiffness
and the state variables agree up to round-off (`tests/test_voigt.py`); only the
computing time differs:

| Time per element (one call) | Tensor | Voigt | Factor |
|---|---|---|---|
| CPE4 | 0.81 ms | 0.11 ms | 8 |
| C3D8 | 4.7 ms | 0.31 ms | 15 |

**Recommended workflow for a new material model:** develop and test it in
tensor notation, then add the Voigt version and compare the two with the
conversion functions of `voigt.py` (`strain_to_voigt`, `stress_to_voigt`,
`stiffness_to_voigt`). The conversion of the stiffness assumes the minor
symmetries.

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

in the code `fint[gdof] += finte` and `add_to_matrix(K,gdof,Ke)`.
The contact elements are added to the same global quantities `fcont` and `K`
after the element loop.

In thermomechanical models this also holds for the temperature rows: heat
conduction, heat capacity and plastic dissipation come from the element loop
(`fint`, `fdyn`), frictional heat and heat transfer between the contact
surfaces from the contact loop (`fcont`). They are added in the residual
(Section 2.5), see [`heat_sources.md`](heat_sources.md).

Rotational dofs of coupling reference nodes are appended at the **end** of the
global vector (index $\ge n_{df}\,n_{np}$), since the continuum elements have
no rotations.

#### Sparse storage of the global stiffness matrix

An entry $K_{IJ}$ is only non-zero if the dofs $I$ and $J$ belong to a common
element, contact pair or constraint. The number of non-zero entries per row is
therefore bounded (interior node of a regular C3D8 mesh: 27 neighbouring
nodes, 81 entries) and does not depend on the size of the model. A dense
matrix stores all $n^2$ entries, and its factorization needs
$\mathcal O(n^3)$ operations. The code stores the non-zero entries only
(`sparse_matrix.py`):

1. **Collect.** `SparseAssembler` appends every element or contact matrix as
   triplets $(I,J,K_{IJ})$ (coordinate format, COO). Nothing is summed up yet,
   so an entry can occur several times.
2. **Sum up.** After the element and contact loops, `tocsr()` converts the
   triplets into compressed row storage (CSR: values, column indices, start of
   every row). Entries with the same $(I,J)$ are added in this step, which is
   the assembly operator $\mathsf A$.
3. **Reduce and solve.** The free dofs are selected by index, or the
   constraints are eliminated with the sparse matrix $\mathbf T_F$
   (Section 2.9c). The result is solved with a sparse LU decomposition
   (Section 2.5).

Example: for two truss elements with the stiffness $k$ and the dofs $(0,1)$
and $(1,2)$, the triplets $(1,1,k)$ of the first and $(1,1,k)$ of the second
element are stored separately and become $K_{11}=2k$ in `tocsr()`.

The sparse storage changes the storage and the solution, **not** the element
loop. Times for one assembly and one solution, 2D block (3200 CPE4 elements,
6642 dofs):

| | Element loop and contact | Solution |
|---|---|---|
| dense matrix, tensor notation | 2.9 s | 1.6 s |
| sparse matrix, tensor notation | 3.0 s | 0.05 s |
| sparse matrix, Voigt notation | 0.42 s | 0.05 s |

With the sparse solver the element loop dominates the computing time, which
is why the Voigt version of the element (Section 2.3) is worthwhile for larger
models. (Times measured on one computer; only the ratios are meaningful. They
can be repeated with `python benchmarks/bench_2d.py 40 --dense`, the element
times of Section 2.3 with `python benchmarks/bench_2d.py --element`.)

A dense `numpy` matrix is still accepted by `add_to_matrix` and by the solver;
the tests use it to compare both.

### 2.5 Residual, Newton-Raphson method and load increments

**Residual** and **tangent**:

```math
\mathbf R(\mathbf u) = \mathbf f^{int}(\mathbf u) + \mathbf f^{vol} + \mathbf f^{sur}(t) + \mathbf f^{dyn} + \mathbf f^{cont}(\mathbf u),
\qquad
\mathbf K = -\frac{\partial\mathbf R}{\partial\mathbf u}
= \mathbf K^{mat} + \mathbf K^{cont} .
```

(`fint` is already negative, `fsur` are the nodal loads `*CLOAD`.)

**Steps and increments:** The analysis consists of one or several steps
(`*STEP`), which are divided into increments $t_n = t_{n-1}+\Delta t$. Without
convergence the increment is repeated with $\Delta t/2$ (cutback), after fast
convergence $\Delta t$ is increased again (rules: README, `*STATIC`). At the
beginning of every increment:

1. $\lambda_n=\lambda(t_n)$ from the load curve of the step,
2. $\mathbf f^{sur}$ and $\mathbf u_D$ (Dirichlet values are set directly). In
   the first step or with an amplitude, $\mathbf f^{sur}=\lambda_n\hat{\mathbf F}$ and
   $\mathbf u_D=\lambda_n\hat{\mathbf u}$. In a later step without amplitude the
   values change from those at the beginning of the step to the new ones,
   $(1-\lambda_n)(\cdot)_0+\lambda_n(\cdot)_1$,
3. set the dependent dofs consistently: $\mathbf u_s=\mathbf C\mathbf u_m$.

The Newton iteration starts from the last converged state $\mathbf u_{n-1}$. With
`*STEP, EXTRAPOLATION=LINEAR` it starts from

```math
\mathbf u^{(0)}=\mathbf u_{n-1}+\frac{\Delta t_n}{\Delta t_{n-1}}
\left(\mathbf u_{n-1}-\mathbf u_{n-2}\right)
```

(not in the first increment of a step). Only the start vector is changed, not
the solution. It is important for sliding bodies: otherwise the prescribed
displacement is first a large deformation of the body, because the friction
sticks in the first iteration.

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

The system of equations is solved with a sparse direct solver (SuperLU,
`scipy.sparse.linalg.splu`, or optionally PARDISO on several cores, option
`--solver`), which also works for the non-symmetric matrices of
friction. Beforehand it is checked whether dofs without stiffness exist (e.g.
unconnected nodes or rotations that are not coupled). A singular system (rigid
body motion) gives an error message, a very large estimated condition number a
warning.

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

The movement of the anchor point is the irreversible slip. The dissipated work
of the node in the increment is

```math
D = \mu_f\,p\left(\lvert g_T\rvert-\frac{\mu_f\,p}{\epsilon_T}\right)\ge 0
\quad\text{(slip)},\qquad D=0\quad\text{(stick)} .
```

In thermomechanical models it heats the two surfaces, see
[`heat_sources.md`](heat_sources.md).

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
  surface (line and plane triangle: closed form; bilinear quadrilateral: Newton iteration for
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
  facets (3D: Sutherland–Hodgman clipping of the quadrilaterals or triangles in the
  auxiliary plane of the slave facet, triangulation, 7-point rule). Hence the
  formulation passes the patch test also for non-matching meshes, also with
  different faces: C3D8 (4 nodes), C3D4 (3 nodes), C3D10 (6 nodes, straight edges).
  Nodes $f$ of the slave facets which are not tied here (slave nodes of another tie, nodes
  of the master surface) keep their displacement and get their part of $\mathbf D$ on the right-hand side:
  $\mathbf D_{ss}\mathbf u_s = \mathbf M\mathbf u_m - \mathbf D_{sf}\mathbf u_f$.
  Their weight functions are distributed to the tied neighbours in equal parts,
  $W_s = N_s + \sum_f c_{fs}N_f$ with $\sum_s c_{fs}=1$ ($W_s$ replaces $N^s_i$ in $\mathbf D$, $\mathbf M$).
  The sum of the weights remains 1, and the patch test is passed in this case as well.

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
  normalized afterwards (C3D10 faces: corner nodes $A_i=0$, mid-side nodes $1/3$ of
  the face area, as for a constant pressure). In 2D only the rotation about $z$ is used;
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
for every step, for every increment:       *STEP, *STATIC
    lam_n = lam(t_n); f_sur, u_D; u_s = C u_m
    while ||R|| > tol:                     Newton
        assembly           -> f_int, f_vol, K triplets   (elements)
        contact            -> f_cont, K triplets         (+ friction)
        K = tocsr()                                      (sum up triplets)
        R = f_int + f_vol + f_sur + f_dyn + f_cont
        solve:  K_FF du_F = R_F  or  T_F^T K T_F du_F = T_F^T R
        friction: step length alpha
    no convergence: u = u_n, repeat with dt/2            (cutback)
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
| [`src_FEM/main/sparse_matrix.py`](../src_FEM/main/sparse_matrix.py) | sparse global stiffness matrix (triplets, CSR) |
| [`src_FEM/main/solve.py`](../src_FEM/main/solve.py) | solution of the (reduced) linear system |
| [`src_FEM/main/tie_constraint.py`](../src_FEM/main/tie_constraint.py) | tie (NTS, mortar) and elimination of all constraints |
| [`src_FEM/main/coupling_constraint.py`](../src_FEM/main/coupling_constraint.py) | couplings RBE2/RBE3, rotational dofs |
| [`src_FEM/main/pretension.py`](../src_FEM/main/pretension.py) | bolt pretension, see [`bolt_pretension.md`](bolt_pretension.md) |
| [`src_FEM/main/help_functions.py`](../src_FEM/main/help_functions.py) | load curve $\lambda(t)$ |
| [`src_FEM/element/ansatz_function.py`](../src_FEM/element/ansatz_function.py) | Gauss points, shape functions (elements, 3D contact, tie), B-matrix |
| [`src_FEM/element/element_linear_elastic.py`](../src_FEM/element/element_linear_elastic.py) | continuum element 2D/3D, tensor notation |
| [`src_FEM/element/element_linear_elastic_voigt.py`](../src_FEM/element/element_linear_elastic_voigt.py) | continuum element 2D/3D, Voigt notation |
| [`src_FEM/element/element_linear_elastic_1d.py`](../src_FEM/element/element_linear_elastic_1d.py) | truss element 1D |
| [`src_FEM/element/element_truss.py`](../src_FEM/element/element_truss.py), [`element_spring.py`](../src_FEM/element/element_spring.py), [`element_spring_groove.py`](../src_FEM/element/element_spring_groove.py), [`hertz_material.py`](../src_FEM/element/hertz_material.py) | truss and springs in 3D (T3D2) |
| [`src_FEM/element/hook_material.py`](../src_FEM/element/hook_material.py) | Hooke material, tensor notation |
| [`src_FEM/element/hook_material_voigt.py`](../src_FEM/element/hook_material_voigt.py) | Hooke material, Voigt notation |
| `src_FEM/element/hardening_curve.py`, `j2_material.py`, `j2_material_voigt.py`, `element_plastic.py`, `element_plastic_voigt.py` | J2 plasticity, see [`plasticity.md`](plasticity.md) |
| `src_FEM/element/thermal_expansion.py`, `element_thermoelastic.py`, `element_thermoelastic_voigt.py` | thermomechanics, see [`thermomechanics.md`](thermomechanics.md) |
| `src_FEM/element/j2_thermo_material.py`, `j2_thermo_material_voigt.py`, `element_thermoplastic.py`, `element_thermoplastic_voigt.py` | thermoplasticity, see [`thermoplasticity.md`](thermoplasticity.md) |
| [`src_FEM/element/voigt.py`](../src_FEM/element/voigt.py) | conversion between tensor and Voigt notation |
| [`src_FEM/contact/penalty_contact_rigid.py`](../src_FEM/contact/penalty_contact_rigid.py) | contact with rigid plane / circle |
| [`src_FEM/contact/penalty_contact_nts.py`](../src_FEM/contact/penalty_contact_nts.py) | node-to-segment contact (2D) |
| [`src_FEM/contact/penalty_contact_nts3d.py`](../src_FEM/contact/penalty_contact_nts3d.py), [`penalty_contact_mortar3d.py`](../src_FEM/contact/penalty_contact_mortar3d.py) | 3D contact, see [`contact_3d_surface_to_surface.md`](contact_3d_surface_to_surface.md) |
| [`src_FEM/contact/friction.py`](../src_FEM/contact/friction.py) | Coulomb friction, stabilization, commit |
| [`src_FEM/contact/contact_heat.py`](../src_FEM/contact/contact_heat.py) | frictional heat and heat transfer (2D), see [`heat_sources.md`](heat_sources.md) |
| `src_FEM/main/output_vtk.py`, `create_unstructuredgrid_vtk.py`, `output_terminal.py`, `src_FEM/contact/output_rigid_vtk.py` | output (.vtu, .vtp, terminal) |
| `examples/`, `tests/` | example input files, pytest tests |

### 3.2 Program flow in `FEM.py`

| Step | Section | Position |
|---|---|---|
| Reading the input | – | [`FEM.py:109`](../FEM.py#L109) `read_inp` |
| Rotational dofs of the reference nodes | 2.4 | [`FEM.py:112`](../FEM.py#L112) |
| Tie coefficients (before `input_data`, nodes may be moved) | 2.9a | [`FEM.py:116`](../FEM.py#L116) |
| Coupling coefficients | 2.9b | [`FEM.py:119`](../FEM.py#L119) |
| Element and dof structures | 2.4 | [`FEM.py:121`](../FEM.py#L121) `input_data` |
| Transformation matrix $\mathbf T$ | 2.9c | [`FEM.py:151`](../FEM.py#L151) |
| Setting up the contact pairs | 1.4 | [`FEM.py:155-162`](../FEM.py#L155-L162) |
| Displacement vector `u` (current / converged) | 2.5 | [`FEM.py:179`](../FEM.py#L179) |
| Increment loop, $\lambda(t_n)$ | 2.5 | [`FEM.py:293-318`](../FEM.py#L293-L318) |
| Neumann load $\lambda\hat{\mathbf F}$, Dirichlet values $\lambda\hat{\mathbf u}$ | 1.2 | [`FEM.py:324`](../FEM.py#L324), [`FEM.py:343`](../FEM.py#L343) |
| Setting $\mathbf u_s=\mathbf C\mathbf u_m$ | 2.9c | [`FEM.py:346`](../FEM.py#L346) |
| Newton loop | 2.5 | [`FEM.py:353`](../FEM.py#L353) |
| Assembly of the elements | 2.3/2.4 | [`FEM.py:365`](../FEM.py#L365) |
| Contact contributions per pair | 2.6/2.7 | [`FEM.py:374-390`](../FEM.py#L374-L390) |
| Conversion of the triplets, `K.tocsr()` | 2.4 | [`FEM.py:391`](../FEM.py#L391) |
| Residual $\mathbf R$ | 2.5 | [`FEM.py:395-397`](../FEM.py#L395-L397) |
| Solution and update | 2.5/2.9c | [`FEM.py:402`](../FEM.py#L402) |
| Friction: step length $\alpha$ | 2.8c | [`FEM.py:423-429`](../FEM.py#L423-L429) |
| Commit after convergence (u, anchor points, statVar) | 2.5/2.8 | [`FEM.py:485-489`](../FEM.py#L485-L489) |
| Reaction forces | 2.5/2.9c | [`FEM.py:493-500`](../FEM.py#L493-L500) |
| Constraint forces | 2.9c | [`FEM.py:504`](../FEM.py#L504) |
| Output | – | [`FEM.py:521`](../FEM.py#L521) ff. |

### 3.3 Equations → code

#### Continuum, material, element

| Equation | Section | Position |
|---|---|---|
| Gauss points and weights | 2.2 | [`ansatz_function.py:28`](../src_FEM/element/ansatz_function.py#L28) |
| Shape functions $N_A$, $\partial N_A/\partial\xi$ (1D/2D/3D) | 2.1 | [`ansatz_function.py:137`](../src_FEM/element/ansatz_function.py#L137) (corner coordinates: l. 95) |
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
| Voigt: $\mathbf B$ | 2.3 | [`ansatz_function.py:170-182`](../src_FEM/element/ansatz_function.py#L170-L182) |
| Voigt: $\boldsymbol\varepsilon=\mathbf B\,\mathbf u_e$, material call | 2.3 | [`element_linear_elastic_voigt.py:60`](../src_FEM/element/element_linear_elastic_voigt.py#L60) |
| Voigt: $\mathbf f^{vol}_e$, $\mathbf f^{int}_e$, $\mathbf K_e=\int\mathbf B^T\hat{\mathbb C}\mathbf B\,\mathrm dV$ | 2.3 | [`element_linear_elastic_voigt.py:64-66`](../src_FEM/element/element_linear_elastic_voigt.py#L64-L66) |
| Voigt: $\hat{\mathbb C}$, $\hat{\boldsymbol\sigma}=\hat{\mathbb C}\hat{\boldsymbol\varepsilon}$ | 2.3 | [`hook_material_voigt.py:23-25`](../src_FEM/element/hook_material_voigt.py#L23-L25) |
| Conversion tensor $\leftrightarrow$ Voigt | 2.3 | [`voigt.py:30-50`](../src_FEM/element/voigt.py#L30-L50) |
| Truss: $\mathrm dV = A\,\mathrm dX$ | 2.3 | [`element_linear_elastic_1d.py:59`](../src_FEM/element/element_linear_elastic_1d.py#L59) |
| Truss: $\varepsilon$, $\sigma=E\varepsilon$ | 1.3 | [`element_linear_elastic_1d.py:72-77`](../src_FEM/element/element_linear_elastic_1d.py#L72-L77) |
| Truss: $\mathbf f^{int}_e$, $\mathbf K_e$ | 2.3 | [`element_linear_elastic_1d.py:94`](../src_FEM/element/element_linear_elastic_1d.py#L94), [`:99-100`](../src_FEM/element/element_linear_elastic_1d.py#L99-L100) |

#### Assembly and solution

| Equation | Section | Position |
|---|---|---|
| Element types (`ndm`, `nen`, `nqp`, `nst`, `Element_type`) | 2.1 | [`read_inp.py:259-266`](../src_FEM/main/read_inp.py#L259-L266) |
| Incidence `edof` = $(A-1)n_{df}+i-1$ | 2.4 | [`get_input.py:66-69`](../src_FEM/main/get_input.py#L66-L69) |
| Free / Dirichlet dofs | 2.5 | [`get_input.py:87-107`](../src_FEM/main/get_input.py#L87-L107) |
| Element loop, choice of the element routine | 2.4 | [`assembly.py:50-139`](../src_FEM/main/assembly.py#L50-L139) |
| Assembly operator $\mathsf A$ | 2.4 | [`assembly.py:143-148`](../src_FEM/main/assembly.py#L143-L148) |
| Triplets $(I,J,K_{IJ})$ of the element and contact matrices | 2.4 | [`sparse_matrix.py:37-42`](../src_FEM/main/sparse_matrix.py#L37-L42) |
| Summation of the triplets, CSR matrix | 2.4 | [`sparse_matrix.py:52-59`](../src_FEM/main/sparse_matrix.py#L52-L59) |
| Sparse LU decomposition | 2.5 | [`solve.py:113`](../src_FEM/main/solve.py#L113) |
| Load curve $\lambda(t)$ | 1.2 | [`help_functions.py:13`](../src_FEM/main/help_functions.py#L13) |
| $\mathbf K_{FF}\Delta\mathbf u_F=\mathbf R_F$, update | 2.5 | [`solve.py:157-189`](../src_FEM/main/solve.py#L157-L189) |
| Check for missing stiffness / singularity | 2.5 | [`solve.py:116`](../src_FEM/main/solve.py#L116) |
| $\mathbf T_F^T\mathbf K\mathbf T_F\,\Delta\mathbf u_F=\mathbf T_F^T\mathbf R$ | 2.9c | [`solve.py:192-214`](../src_FEM/main/solve.py#L192-L214) |

#### Contact and friction

| Equation | Section | Position |
|---|---|---|
| Contact parameters, checks, friction history | 1.4 | [`get_input.py:157`](../src_FEM/main/get_input.py#L157) `input_contact` |
| Rigid plane: $g_N$, $\mathbf n$ | 1.4.1 | [`penalty_contact_rigid.py:58-61`](../src_FEM/contact/penalty_contact_rigid.py#L58-L61) |
| Rigid circle: $g_N$, $\mathbf n$, $\partial\mathbf n/\partial\mathbf x$, half circle | 1.4.1/2.6 | [`penalty_contact_rigid.py:63-76`](../src_FEM/contact/penalty_contact_rigid.py#L63-L76) |
| $\mathbf f_A=-\epsilon_N g_N\mathbf n$ | 2.6 | [`penalty_contact_rigid.py:115`](../src_FEM/contact/penalty_contact_rigid.py#L115) |
| $\mathbf K_{AA}$ | 2.6 | [`penalty_contact_rigid.py:117-120`](../src_FEM/contact/penalty_contact_rigid.py#L117-L120) |
| Rigid friction: anchor point, call, history | 2.8b | [`penalty_contact_rigid.py:122-140`](../src_FEM/contact/penalty_contact_rigid.py#L122-L140) |
| NTS kinematics $l,\mathbf a,\mathbf n,\xi,g_N$ | 2.7 | [`penalty_contact_nts.py:53`](../src_FEM/contact/penalty_contact_nts.py#L53) |
| Vectors $\mathbf N,\mathbf T,\mathbf N_0$ | 2.7 | [`penalty_contact_nts.py:68-70`](../src_FEM/contact/penalty_contact_nts.py#L68-L70) |
| $\mathbf f^c$, $\mathbf K^c$ | 2.7 | [`penalty_contact_nts.py:72-74`](../src_FEM/contact/penalty_contact_nts.py#L72-L74) |
| Contact search (brute force, smallest $\lvert g_N\rvert$) | 2.7 | [`penalty_contact_nts.py:115-123`](../src_FEM/contact/penalty_contact_nts.py#L115-L123) |
| Adding to $\mathbf f^{cont}$, $\mathbf K$ | 2.7 | [`penalty_contact_nts.py:130-136`](../src_FEM/contact/penalty_contact_nts.py#L130-L136) |
| NTS friction: call, history | 2.8a | [`penalty_contact_nts.py:138-151`](../src_FEM/contact/penalty_contact_nts.py#L138-L151) |
| Anchor point $\xi_0$ (new contact, segment change) | 2.8a | [`penalty_contact_nts.py:179`](../src_FEM/contact/penalty_contact_nts.py#L179) |
| Control parameters `ALPHA_MIN`, `TANGENT` | 2.8c | [`friction.py:73-79`](../src_FEM/contact/friction.py#L73-L79) |
| NTS: $p$, $g_T$, $\mathbf T_0$, $\partial\mathbf T_0/\partial\mathbf u_c$ | 2.8a | [`friction.py:92-104`](../src_FEM/contact/friction.py#L92-L104) |
| NTS: return mapping and tangents | 2.8a | [`friction.py:106-120`](../src_FEM/contact/friction.py#L106-L120) |
| NTS: new anchor point, step length data | 2.8a/c | [`friction.py:122-130`](../src_FEM/contact/friction.py#L122-L130) |
| NTS: dissipated work $D$, heat flow | 2.8a | [`contact_heat.py:75`](../src_FEM/contact/contact_heat.py#L75), [`contact_heat.py:99`](../src_FEM/contact/contact_heat.py#L99) |
| Rigid: $\mathbf P$, $\mathbf g_T$, $\mathbf G$ | 2.8b | [`friction.py:140-147`](../src_FEM/contact/friction.py#L140-L147) |
| Rigid: return mapping and tangents | 2.8b | [`friction.py:149-165`](../src_FEM/contact/friction.py#L149-L165) |
| Commit of the anchor points | 1.4.2 | [`friction.py:175`](../src_FEM/contact/friction.py#L175) `friction_commit` |
| Step length $\alpha$ | 2.8c | [`friction.py:193-200`](../src_FEM/contact/friction.py#L193-L200) |

#### Constraints

| Equation | Section | Position |
|---|---|---|
| Shape functions line / quadrilateral of the master facets | 2.1/2.9a | [`ansatz_function.py:137`](../src_FEM/element/ansatz_function.py#L137) |
| Projection onto line / quadrilateral (Newton) / triangle | 2.9a | [`tie_constraint.py:73`](../src_FEM/main/tie_constraint.py#L73), [`:84`](../src_FEM/main/tie_constraint.py#L84), [`:110`](../src_FEM/main/tie_constraint.py#L110) |
| Mortar integration rules | 2.2 | [`tie_constraint.py:162-173`](../src_FEM/main/tie_constraint.py#L162-L173) |
| Clipping (Sutherland–Hodgman) | 2.9a | [`tie_constraint.py:182`](../src_FEM/main/tie_constraint.py#L182) |
| node-to-surface: $\mathbf u_s=\sum N_a\mathbf u_a$ | 2.9a | [`tie_constraint.py:215`](../src_FEM/main/tie_constraint.py#L215) |
| Mortar line: $\mathbf D_e$, $\mathbf M_e$ | 2.9a | [`tie_constraint.py:251`](../src_FEM/main/tie_constraint.py#L251) |
| Mortar surface: overlap, triangulation, $\mathbf D_e$, $\mathbf M_e$ | 2.9a | [`tie_constraint.py:277`](../src_FEM/main/tie_constraint.py#L277) |
| Assembly of $\mathbf D,\mathbf M$, $\mathbf C=\mathbf D^{-1}\mathbf M$ | 2.9a | [`tie_constraint.py:322-402`](../src_FEM/main/tie_constraint.py#L322-L402) (solution l. 385) |
| Tie preprocessing (tolerance, slave selection) | 2.9a | [`tie_constraint.py:408`](../src_FEM/main/tie_constraint.py#L408) |
| Matrix $\mathbf A$, rules for Dirichlet conflicts | 2.9c | [`tie_constraint.py:535-582`](../src_FEM/main/tie_constraint.py#L535-L582) |
| Resolving chains $\mathbf T\leftarrow\mathbf A\mathbf T$ | 2.9c | [`tie_constraint.py:596-604`](../src_FEM/main/tie_constraint.py#L596-L604) |
| $\mathbf T$, $\mathbf T_F$, $\mathbf T_s$ | 2.9c | [`tie_constraint.py:611-625`](../src_FEM/main/tie_constraint.py#L611-L625) |
| Reaction forces $-(\mathbf T^T\mathbf R)_D$ | 2.9c | [`tie_constraint.py:633`](../src_FEM/main/tie_constraint.py#L633) |
| $\mathbf u_s=\mathbf T_s\mathbf u_I$ | 2.9c | [`tie_constraint.py:643`](../src_FEM/main/tie_constraint.py#L643) |
| Constraint forces | 2.9c | [`tie_constraint.py:653`](../src_FEM/main/tie_constraint.py#L653) |
| Cross product matrix $[\mathbf r]_\times$ | 2.9b | [`coupling_constraint.py:81`](../src_FEM/main/coupling_constraint.py#L81) |
| Rotational dofs of the reference nodes | 2.4 | [`coupling_constraint.py:91`](../src_FEM/main/coupling_constraint.py#L91) |
| Tributary areas $A_i$, weight function $f$ | 2.9b | [`coupling_constraint.py:134`](../src_FEM/main/coupling_constraint.py#L134), [`:150`](../src_FEM/main/coupling_constraint.py#L155) |
| RBE2: $\mathbf u_i=\mathbf u_R-[\mathbf r_i]_\times\boldsymbol\theta_R$ | 1.6/2.9b | [`coupling_constraint.py:258`](../src_FEM/main/coupling_constraint.py#L258) |
| RBE3: $\mathbf X_c$, $\mathbf J$, $\mathbf J^{-1}$, $\mathbf G_i$ | 1.6/2.9b | [`coupling_constraint.py:281-306`](../src_FEM/main/coupling_constraint.py#L281-L306) |
| RBE3: $\mathbf u_R$, $\boldsymbol\theta_R$ as constraints | 2.9b | [`coupling_constraint.py:314-335`](../src_FEM/main/coupling_constraint.py#L314-L335) |

### 3.4 Main data structures

* `elements[e]` (`get_input.py`): `mat` (material: `Element_type`,
  `Parameter`, e.g. `[E, nu]` or `[E, A]`), `nen`, `nqp`, `nst` (can differ
  between the elements), `cn` (nodes), `edof` (`[ndf][nen]` global
  dofs), `Xe` (`[ndm][nen]` coordinates), `statVar`, `statVar0` (current /
  converged state variables; 2D/3D: 9 stress components + volume).
* `K` (`FEM.py`): `SparseAssembler` during the assembly, afterwards a
  `scipy.sparse` CSR matrix `[nall, nall]`.
* `u` (`FEM.py`): `[nall, 2]`, column 0 current iteration, column 1 last
  converged increment (used e.g. for the friction anchor points of new
  contacts).
* `contact` (`get_input.py:157`): `penalty`, `slave_nodes`, `type` (`plane`,
  `circle`, `nts`, `mortar`), geometry (`X_R`, `normal`, `radius`, `half`, `u_R`,
  `master_segments`), friction (`mu`, `eps_T`, `hist`, `hist_trial`,
  `slipdir`, `lambda_n`), heat (`heat`, `friction_work`) and output (`gap`, `nactive`, `state`, `tforce`,
  `fcont`).
* `tie` (`tie_constraint.py:631`): `T`, `TF`, `Ts`, `slaveDofs`, `indepDofs`,
  `freeIndepDofs`, `tieDofs`.

### 3.5 Adding a new element / material

1. Create a new element routine with the same signature as
   `element_linear_elastic(e,ndm,ndf,nen,nqp,nst,mat,b_vec,Xe,ue,statVar,statVar0)`;
   it returns `(fvole, fdyne, finte, Ke)` with the sign convention
   `finte = -∫ Bᵀσ dV` and `Ke = -∂finte/∂u`.
2. Add a branch for the new `Element_type` in
   [`assembly.py:67-139`](../src_FEM/main/assembly.py#L67-L139).
3. Register the element type or material parameters in
   [`read_inp.py:259`](../src_FEM/main/read_inp.py#L259).
4. For inelastic material, store the history variables in `statVar` and read
   them from `statVar0`; the commit after convergence is already done in
   [`FEM.py:488-489`](../FEM.py#L488-L489).

For a new material law of the continuum elements without history variables, the element
routine can be reused: write a material routine with the interface of
`hook_material(tdm,mat_parameter,eps)`, which returns `(sig, EE)`, and call it in
the element routine instead of `hook_material`. Start in tensor notation; a Voigt version (interface of
`hook_material_voigt(mat_parameter,eps)`, returns `(sig, DD)`) can be added
after testing, see the workflow in Section 2.3.

### 3.6 Notes and limitations

* Small strain theory, Hooke material or J2 plasticity
  ([`plasticity.md`](plasticity.md)) (springs: Hertz force law), statics
  (`fdyn = 0`, exception: heat capacity in thermomechanical models, see
  [`thermomechanics.md`](thermomechanics.md)). Element types of the same dimension can be combined.
* Not described here: 3D contact between deformable bodies
  ([`contact_3d_surface_to_surface.md`](contact_3d_surface_to_surface.md)), bolt
  pretension ([`bolt_pretension.md`](bolt_pretension.md)), 3D trusses and springs
  (README).
* Contact: penalty method (penetration $\sim p_N/\epsilon_N$), node-to-segment
  in 2D with linear segments, brute force search, no self contact;
  two-sided contact may lock (warning).
* The element loop runs in Python and dominates the computing time of most
  models; `FORMULATION=VOIGT` reduces it (Section 2.3).
* The body force `*DLOAD` is not scaled with the load curve.

### References

* P. Wriggers: *Computational Contact Mechanics*, Springer, 2006.
* T. J. R. Hughes: *The Finite Element Method*, Dover, 2000.
* J. C. Simo, T. J. R. Hughes: *Computational Inelasticity*, Springer, 1998
  (return mapping).
* B. I. Wohlmuth: *Discretization Methods and Iterative Solvers Based on
  Domain Decomposition*, Springer, 2001 (mortar methods).
