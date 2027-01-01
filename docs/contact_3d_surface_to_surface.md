# 3D surface-to-surface contact between deformable bodies

Theory and numerical mechanics as the basis of the implementation in Simple-FEM-code
(small strains, Hooke material, C3D8 elements, Newton's method, penalty contact).

Contents

1. Initial state of the code and goal
2. Boundary value problem with contact
3. Kinematics in 3D: projection, normal gap, slip
4. Weak form and regularization (penalty, Lagrange, augmented)
5. Discretization I: node-to-surface (NTS) in 3D
6. Discretization II: mortar method, true surface-to-surface
7. Friction in 3D
8. Algorithmic aspects: search, active set, Newton, choice of the penalty
9. Patch test and verification
10. Implementation plan for Simple-FEM-code
11. References

---

## 1. Initial state of the code and goal

What already existed:

| Component | File | Use for 3D contact |
|---|---|---|
| NTS penalty contact 2D (consistent tangent) | `src_FEM/contact/penalty_contact_nts.py` | structure (search, assembly, output) is transferred to 3D |
| Coulomb friction (return mapping, anchor points as history) | `src_FEM/contact/friction.py` | the algorithm does not depend on the dimension, the tangent space becomes 2D |
| Mortar tie 3D (segmentation, polygon clipping, integration) | `src_FEM/main/tie_constraint.py` (`project_on_quad`, `clip_polygon`, `mortar_quad`) | the geometric core routines for mortar contact are already there |
| C3D8 faces `S1`..`S6` as element surfaces | `read_inp.py` | slave and master surface as `*SURFACE, TYPE=ELEMENT` |

Goal: contact between two deformable 3D bodies where both sides are discretized as surfaces
(surface-to-surface), frictionless and later with Coulomb friction, embedded in the existing
Newton solver (`rsd = fint + fvol + fsur + fcont`, `K = -d rsd/du`).

---

## 2. Boundary value problem with contact

Two bodies $\Omega^{(1)}$ (slave) and $\Omega^{(2)}$ (master). For each body equilibrium,
kinematics ($\boldsymbol\varepsilon = \operatorname{sym}\nabla\mathbf u$) and Hooke's law
($\boldsymbol\sigma = \mathbb C:\boldsymbol\varepsilon$) hold with Dirichlet and Neumann boundaries.
In addition there is the potential contact boundary $\Gamma_c^{(1)}$, $\Gamma_c^{(2)}$.

The contact traction on the slave side is split into:

$$
\mathbf t^{(1)} = \boldsymbol\sigma^{(1)}\mathbf n^{(1)} = p_N\,\mathbf n + \mathbf t_T ,
\qquad \mathbf n := \text{outward normal of the master surface}
$$

**Normal contact (Hertz–Signorini–Moreau / KKT conditions):**

$$
g_N \ge 0, \qquad p_N \le 0, \qquad p_N\, g_N = 0
$$

No penetration, only pressure, pressure only if the gap is closed. This is an inequality
constraint, the problem is a variational inequality and therefore non-smooth. Hence either a
regularization (penalty) or an active set strategy (Lagrange multipliers) is needed.

**Tangential contact (Coulomb):**

$$
\Phi = \|\mathbf t_T\| - \mu |p_N| \le 0, \qquad
\dot{\mathbf g}_T - \dot\gamma\,\frac{\mathbf t_T}{\|\mathbf t_T\|} = \mathbf 0, \qquad
\dot\gamma \ge 0,\; \dot\gamma\,\Phi = 0
$$

This is formally identical to plasticity: $\Phi$ is the yield function, the slip plays the role
of the plastic strain (see `friction.py`).

**Small strains, large sliding?** The code is geometrically linear for the bodies, but the contact
kinematics is evaluated in the current configuration $\mathbf x = \mathbf X + \mathbf u$ (as in
2D contact). Relative displacements over several facets are therefore possible, and the tangent
contains geometric terms from the rotation of the master surface.

---

## 3. Kinematics in 3D

### 3.1 Parametrization of the master surface

A master facet (C3D8 face, bilinear quadrilateral) with the nodes $\mathbf x_a$, $a=1..4$:

$$
\mathbf x_m(\xi^1,\xi^2) = \sum_{a=1}^4 N_a(\xi^1,\xi^2)\,\mathbf x_a, \qquad (\xi^1,\xi^2)\in[-1,1]^2
$$

Convective basis, metric and curvature:

$$
\mathbf a_\alpha = \mathbf x_{m,\alpha}, \qquad
m_{\alpha\beta} = \mathbf a_\alpha\cdot\mathbf a_\beta, \qquad
m^{\alpha\beta} = (m_{\alpha\beta})^{-1}, \qquad
\mathbf n = \frac{\mathbf a_1\times\mathbf a_2}{\|\mathbf a_1\times\mathbf a_2\|}, \qquad
h_{\alpha\beta} = \mathbf x_{m,\alpha\beta}\cdot\mathbf n
$$

For the bilinear quadrilateral $\mathbf x_{m,11}=\mathbf x_{m,22}=\mathbf 0$, only
$h_{12}=h_{21}=\tfrac14(\mathbf x_1-\mathbf x_2+\mathbf x_3-\mathbf x_4)\cdot\mathbf n$ is
non-zero (warped facet). For plane facets $h_{\alpha\beta}=0$.

With the node order of the C3D8 faces (`S1`..`S6`) in `read_inp.py`,
$\mathbf a_1\times\mathbf a_2$ points into the body. When the input is read, the order is
therefore checked for every facet (normal against the vector element center → facet center) and
reversed if necessary, so that $\mathbf n$ always points out of the master body.

### 3.2 Closest point projection

For a slave point $\mathbf x_s$ the closest point $\bar{\boldsymbol\xi}$ on the master surface is
searched:

$$
\bar{\boldsymbol\xi} = \arg\min_{\boldsymbol\xi}\|\mathbf x_s - \mathbf x_m(\boldsymbol\xi)\|
\quad\Longleftrightarrow\quad
r_\alpha(\boldsymbol\xi) = \big(\mathbf x_s - \mathbf x_m(\boldsymbol\xi)\big)\cdot\mathbf a_\alpha = 0
$$

Nonlinear in $\boldsymbol\xi$, solved with a local Newton iteration (`project_on_quad` already
does this):

$$
A_{\alpha\beta}\,\Delta\xi^\beta = r_\alpha, \qquad
A_{\alpha\beta} = m_{\alpha\beta} - g_N\,h_{\alpha\beta}
$$

Valid if $\bar\xi^\alpha\in[-1,1]$ (with a small tolerance at the edges).

### 3.3 Normal gap

$$
g_N = \big(\mathbf x_s - \mathbf x_m(\bar{\boldsymbol\xi})\big)\cdot\bar{\mathbf n}
$$

$g_N<0$ means penetration. Sign convention as in the 2D code.

### 3.4 Tangential slip

The relative motion in the tangential direction is measured by the change of the convective
coordinates:

$$
\dot{\mathbf g}_T = \dot{\bar\xi}^\alpha\,\mathbf a_\alpha ,
\qquad
\|\dot{\mathbf g}_T\| = \sqrt{m_{\alpha\beta}\,\dot{\bar\xi}^\alpha\dot{\bar\xi}^\beta}
$$

(objective measure: the slave point moves relative to the material of the master surface).

In practice (as in the 2D code): every sticking slave point has an anchor point
$\boldsymbol\xi_0$ on the master surface (history variable). The tangential gap is

$$
g_{T\alpha} = \big(\mathbf x_s - \mathbf x_m(\boldsymbol\xi_0)\big)\cdot\mathbf a_\alpha ,
\qquad
\mathbf g_T = g_{T\alpha}\,\mathbf a^\alpha, \quad \mathbf a^\alpha = m^{\alpha\beta}\mathbf a_\beta
$$

---

## 4. Weak form and regularization

Principle of virtual work for both bodies plus the contact contribution (integrated on the slave
side):

$$
\sum_{i=1}^2\left[\int_{\Omega^{(i)}}\boldsymbol\sigma:\delta\boldsymbol\varepsilon\,dV
- \int_{\Omega^{(i)}}\mathbf b\cdot\delta\mathbf u\,dV
- \int_{\Gamma_\sigma^{(i)}}\bar{\mathbf t}\cdot\delta\mathbf u\,dA\right]
+ \underbrace{\int_{\Gamma_c^{(1)}}\big(-p_N\,\delta g_N - \mathbf t_T\cdot\delta\mathbf g_T\big)\,dA}_{\delta W_c}
= 0
$$

(Sign of $p_N$ such that $p_N\le0$ is pressure; $-p_N\,\delta g_N$ is the work of the contact
pressure on the virtual gap.)

Three ways to fulfil the KKT conditions:

| Method | Contact pressure | Advantages | Disadvantages |
|---|---|---|---|
| **Penalty** | $p_N = \varepsilon_N\langle -g_N\rangle$ | no additional unknowns, fits directly to the existing solver | penetration $\sim 1/\varepsilon_N$, conditioning for large $\varepsilon_N$ |
| **Lagrange multipliers** | $p_N = \lambda_N$ (unknown) | condition fulfilled exactly | saddle point problem, active set necessary; can be condensed with dual mortar shape functions |
| **Augmented Lagrange** (Uzawa) | $p_N = \langle\lambda_N + \varepsilon_N(-g_N)\rangle$ | exact after the Uzawa loop, moderate $\varepsilon_N$ | outer loop, slower convergence |

For Simple-FEM-code: **penalty** (as in 2D), with the later option of an augmented Lagrange loop
around the Newton solver (little invasive: $\lambda$ per slave node as history, update after
convergence).

Penalty potential (frictionless):

$$
\Pi_c = \frac{\varepsilon_N}{2}\int_{\Gamma_c^{(1)}}\langle -g_N\rangle^2\,dA,
\qquad
\delta\Pi_c = -\int \varepsilon_N\langle -g_N\rangle\,\delta g_N\,dA,
\qquad
\Delta\delta\Pi_c = \int \varepsilon_N H(-g_N)\big(\Delta g_N\,\delta g_N + g_N\,\Delta\delta g_N\big)\,dA
$$

The second term $g_N\,\Delta\delta g_N$ is the geometric part (rotation of the normal, motion of
the projection point). It is necessary for quadratic convergence; it is small for small
penetrations, but not negligible as soon as sliding occurs.

---

## 5. Discretization I: node-to-surface (NTS) in 3D

The direct step from the existing 2D code: the integral is replaced by a sum over the slave nodes
(collocation), $\int(\cdot)\,dA \approx \sum_s A_s(\cdot)_s$, or without area weight as in the 2D
code.

Contact element: slave node $s$ + 4 master nodes, $3\cdot5 = 15$ dofs,
$\delta\mathbf u_c = [\delta\mathbf u_s,\delta\mathbf u_1,\ldots,\delta\mathbf u_4]$.

### 5.1 Variation

$$
\delta g_N = \big(\delta\mathbf u_s - \sum_a N_a(\bar{\boldsymbol\xi})\,\delta\mathbf u_a\big)\cdot\mathbf n
= \mathbf N\cdot\delta\mathbf u_c ,
\qquad
\mathbf N = [\,\mathbf n,\;-N_1\mathbf n,\;\ldots,\;-N_4\mathbf n\,]
$$

($\delta\bar\xi$ and $\delta\mathbf n$ drop out, because $\mathbf a_\alpha\perp\mathbf n$ and
$\delta\mathbf n\perp\mathbf n$.)

### 5.2 Auxiliary vectors

$$
\mathbf T_\alpha = [\,\mathbf a_\alpha,\;-N_1\mathbf a_\alpha,\;\ldots,\;-N_4\mathbf a_\alpha\,],
\qquad
\mathbf N_\alpha = [\,\mathbf 0,\;N_{1,\alpha}\mathbf n,\;\ldots,\;N_{4,\alpha}\mathbf n\,]
$$

i.e. $\mathbf T_\alpha\cdot\delta\mathbf u_c = (\delta\mathbf x_s-\delta\mathbf x_m)\cdot\mathbf a_\alpha$
and $\mathbf N_\alpha\cdot\delta\mathbf u_c = \mathbf n\cdot\delta\mathbf x_{m,\alpha}$.

Variation of the projection point (from the linearization of $r_\alpha=0$):

$$
\delta\bar\xi^\alpha = \mathbf D^\alpha\cdot\delta\mathbf u_c,
\qquad
\mathbf D^\alpha = (A^{-1})^{\alpha\beta}\big(\mathbf T_\beta + g_N\,\mathbf N_\beta\big)
$$

### 5.3 Linearization of $\delta g_N$

$$
\Delta\delta g_N =
-\big(\delta^\alpha_\gamma - g_N\,m^{\alpha\beta}h_{\beta\gamma}\big)
\big(\mathbf N_\alpha\otimes\mathbf D^\gamma + \mathbf D^\gamma\otimes\mathbf N_\alpha\big)
-\big(h_{\alpha\gamma} - g_N\,h_{\alpha\beta}m^{\beta\delta}h_{\delta\gamma}\big)\,\mathbf D^\alpha\otimes\mathbf D^\gamma
+ g_N\,m^{\alpha\gamma}\,\mathbf N_\alpha\otimes\mathbf N_\gamma
$$

(Summation over repeated Greek indices, $\alpha,\beta,\gamma,\delta\in\{1,2\}$.)
The formula is symmetric and was checked against a finite difference Hessian of $g_N$ for a
warped bilinear quadrilateral (deviation $\approx 10^{-8}$, i.e. the FD error).

Check: for the straight line in 2D ($h=0$, $m=l^2$, one index) exactly
$\Delta\delta g_N = -\tfrac1l(\mathbf T\otimes\mathbf N_0 + \mathbf N_0\otimes\mathbf T) - \tfrac{g}{l^2}\mathbf N_0\otimes\mathbf N_0$
is obtained, the formula of `penalty_contact_nts.py`.

### 5.4 Residual and tangent of the contact element

$$
\mathbf f_c = -\varepsilon_N\,g_N\,\mathbf N,
\qquad
\mathbf K_c = \varepsilon_N\big(\mathbf N\otimes\mathbf N + g_N\,\Delta\delta g_N\big)
\qquad (g_N<0)
$$

### 5.5 Why NTS alone is not sufficient

- **Contact patch test:** a constant pressure is not transferred exactly across non-conforming
  meshes with NTS (one-pass); the errors remain when the mesh is refined.
- **Two-pass** (each body is the slave once) passes the patch test, but locks (overconstrained,
  LBB violated), see the warning in the README.
- **Non-smoothness:** $\mathbf n$ jumps at edges/corners between master facets; a slave node can
  switch between facets or have no valid projection (convex edge: "projection gap", concave edge:
  two projections). This disturbs the Newton convergence.

NTS in 3D is nevertheless a valuable first step: simple, robust in many cases, and all kinematics
routines are reused for mortar.

---

## 6. Discretization II: mortar method (surface-to-surface)

Idea: the contact condition is not enforced point-wise but **weakly (in an integral sense)** over
the slave surface. This is the same principle as in the existing mortar tie
($D\,\mathbf u_s = M\,\mathbf u_m$), only with an inequality instead of an equality.

### 6.1 Discrete contact traction and weighted gap

The contact pressure is interpolated on the slave surface:

$$
p_N^h = \sum_j \Phi_j\,p_j
$$

with standard shape functions $\Phi_j = N^s_j$ or **dual shape functions** (biorthogonal:
$\int\Phi_j N^s_k\,dA = \delta_{jk}\int N^s_k\,dA$, gives a diagonal $D$).

Weighted gap per slave node $j$:

$$
\tilde g_j = \int_{\Gamma_c^{(1),h}} \Phi_j\, g_N\, dA
\;\approx\; \int \Phi_j\,\mathbf n_j\cdot\Big(\sum_k N^s_k\mathbf x_k - \sum_l N^m_l(\hat{\boldsymbol\xi})\,\mathbf x_l\Big)\,dA
$$

In matrix form (similar to the tie): $\tilde g_j = \mathbf n_j\cdot\big(\sum_k D_{jk}\mathbf x_k - \sum_l M_{jl}\mathbf x_l\big)$ with

$$
D_{jk} = \int \Phi_j N^s_k\,dA, \qquad M_{jl} = \int \Phi_j N^m_l\,dA
$$

The KKT conditions then hold **node-wise for the weighted quantities**:
$\tilde g_j\ge0,\; p_j\le0,\; p_j\tilde g_j = 0$.

### 6.2 Normals

For mortar, **averaged nodal normals** $\mathbf n_j$ on the slave side are used (mean of the facet
normals of the adjacent slave facets, normalized). The normal field is then continuous, and the
edge and corner problems of NTS vanish to a large extent. The projection from the slave to the
master is done along $\mathbf n_j$ (or the interpolated normal field).

### 6.3 Segmentation and integration (3D)

The integral has to be evaluated over subareas on which the integrands are smooth (otherwise the
patch test is not exact). For every pair of slave facet / master facet (after a coarse search):

1. **Auxiliary plane:** plane through the center of the slave facet with its normal.
2. **Projection** of all 4 slave and 4 master nodes onto this plane.
3. **Polygon clipping** (Sutherland–Hodgman, both quadrilaterals convex) gives the overlap polygon
   (`clip_polygon` in the tie code).
4. **Triangulation** of the polygon (fan around the center).
5. **Gauss integration** on every triangle (e.g. 7-point rule, already available): for every
   integration point back projection onto the slave and master facet
   $\Rightarrow \boldsymbol\xi^s,\boldsymbol\xi^m$, evaluation of $\Phi_j$, $N^s_k$, $N^m_l$,
   $g_N$.

This assembles $D$, $M$ and $\tilde g_j$. It is exactly the procedure of `mortar_quad`, extended
by $g_N$ in the integrand and the normals.

### 6.4 Penalty mortar (proposal for the code)

Penalty on the weighted gap, scaled with the nodal area $A_j = \int\Phi_j\,dA$ (so that
$\varepsilon_N$ keeps the unit pressure/length):

$$
p_j = \varepsilon_N\,\frac{\langle -\tilde g_j\rangle}{A_j},
\qquad
\Pi_c = \sum_j \frac{\varepsilon_N}{2A_j}\langle -\tilde g_j\rangle^2
$$

$$
\mathbf f_c = -\sum_j p_j\,\frac{\partial\tilde g_j}{\partial\mathbf u},
\qquad
\mathbf K_c = \sum_{j\,\text{active}} \frac{\varepsilon_N}{A_j}
\Big(\frac{\partial\tilde g_j}{\partial\mathbf u}\otimes\frac{\partial\tilde g_j}{\partial\mathbf u}
+ \tilde g_j\,\frac{\partial^2\tilde g_j}{\partial\mathbf u^2}\Big)
$$

The force on slave node $k$ and master node $l$ is then (in a first approximation, without
variation of the normals and segments):

$$
\mathbf f_k = -\sum_j p_j D_{jk}\,\mathbf n_j, \qquad \mathbf f_l = +\sum_j p_j M_{jl}\,\mathbf n_j
$$

This is the contact counterpart of $\mathbf T^T\mathbf r$ for the tie: the master receives the
forces through $M$ and is therefore in equilibrium with the slave
($\sum_k D_{jk} = \sum_l M_{jl}$ if the facet is completely covered).

### 6.5 Linearization

$\tilde g_j$ depends on $\mathbf u$ through: nodal positions, slave normals $\mathbf n_j$,
projection points $\boldsymbol\xi^s,\boldsymbol\xi^m$ and the **segment boundaries** (corners of
the clip polygon). The complete linearization (Popp et al. 2010) is extensive. Options, sorted by
effort:

| Option | Effort | Convergence |
|---|---|---|
| a) only $D$, $M$, $\mathbf n_j$ frozen, $\partial\tilde g_j/\partial\mathbf u$ from $D$/$M$ | low | linear to superlinear, robust for small sliding |
| b) + variation of the normals and projection points, segment boundaries frozen | medium | almost quadratic |
| c) complete, including the segmentation | high | quadratic |
| d) **complex step differentiation** of the contact force per facet pair | low (numpy supports complex numbers, comparisons in the clipping use the real part) | quadratic up to machine precision, more expensive |

Recommendation: first (a) for the setup and the patch test, then (d) as exact reference or as
tangent for the small examples of the code, later possibly (b)/(c) analytically.

### 6.6 Properties

- Passes the **contact patch test** for non-conforming meshes (one-pass, no locking).
- Optimal convergence rates (mortar is a variationally consistent coupling, inf-sup stable for
  linear elements).
- Smoother contact forces, hardly any dependence on the choice of slave/master (choose the finer
  mesh as slave; for the tie the other way round than in Abaqus, because here the slave is the
  integration side).

---

## 7. Friction in 3D

Algorithm as in `friction.py`, only with a 2D tangent space (return mapping as in J2 plasticity
with a radial return in the tangent plane):

1. Trial: $\mathbf t_T^{tr} = \varepsilon_T\,\mathbf g_T$ (gap to the anchor point $\boldsymbol\xi_0$, Section 3.4).
2. $\Phi^{tr} = \|\mathbf t_T^{tr}\| - \mu\,p$ with $p=\varepsilon_N\langle-g_N\rangle$.
3. Stick ($\Phi^{tr}\le0$): $\mathbf t_T = \mathbf t_T^{tr}$, tangent $\varepsilon_T(\ldots)$.
4. Slip: $\mathbf t_T = \mu p\,\mathbf s$, $\mathbf s = \mathbf t_T^{tr}/\|\mathbf t_T^{tr}\|$; move the
   anchor point such that $\varepsilon_T\mathbf g_T = \mathbf t_T$.
   Non-symmetric tangent:
   $\mu\varepsilon_N\,\mathbf s\otimes\mathbf N + \mu p\,\varepsilon_T/\|\mathbf t^{tr}\|\,(\mathbf 1 - \mathbf s\otimes\mathbf s)(\ldots)$.

New compared with 2D: in 3D $\mathbf s$ is a vector in the tangent plane, the slip direction can
rotate. The term $(\mathbf 1-\mathbf s\otimes\mathbf s)/\|\mathbf t^{tr}\|$ is the "plasticity
tangent" for the change of direction. The stabilizations of the 2D code (slip tangent only for the
same slip direction as in the previous iteration, step length control) carry over with
$\mathbf s_{prev}\cdot\mathbf s > 0$ as criterion.

For mortar: anchor points or weighted slips
$\tilde{\mathbf g}_{T,j} = \int\Phi_j\,\dot{\mathbf g}_T\,dA$ per slave node (objective formulation
according to Gitterle/Popp). For the code: friction first only for NTS 3D.

---

## 8. Algorithmic aspects

**Search.**
- Coarse (global): bounding box of every master facet, enlarged by $\delta$ (e.g. half a typical
  facet size); test a slave point or slave facet only against overlapping boxes. For small models
  brute force as in 2D is sufficient; for larger ones: bucket sort/grid.
- Fine (local): closest point projection, validity $\xi^\alpha\in[-1-\text{tol},1+\text{tol}]$.
- Ambiguities: choose the smallest $|g_N|$ (as in 2D), at edges the facet whose projection lies
  inside; without a valid projection (convex edge) projection onto the nearest edge/corner as
  fallback (NTS).

**Active set.** Penalty: active if $g_N<0$ (or $\tilde g_j<0$). The set may change within the
Newton iteration; for oscillations (node switches between open/closed) it helps to freeze the set
after $k$ iterations and to check it after convergence.

**Newton.** Contact is only piecewise smooth (kink at $g_N=0$, change of the facet). A good
increment size in `*STATIC` is the most important stabilizer. A line search is optional.

**Choice of the penalty parameter.** Guide value $\varepsilon_N \approx c\,E/h$ with $h$ = element
size, $c\in[10,1000]$. Penetration $\approx p/\varepsilon_N$; a too large value deteriorates the
condition of $\mathbf K$. For NTS without area weight $\varepsilon_N$ has the unit force/length (as
before), for mortar pressure/length. This has to be documented clearly in the input.

**Small strains.** The bodies are linear, the contact geometry is evaluated in the current
configuration: the overall problem is nonlinear, Newton's method remains necessary. Large rotations
of the bodies are still not represented correctly (linear kinematics in the continuum).

---

## 9. Patch test and verification

Planned tests (analogous to `tests/`):

1. **Contact patch test 3D:** two blocks, non-conforming meshes at the contact surface (e.g. 3×3 on
   4×4), uniform pressure $\bar p$ at the top, supported at the bottom. Expected: homogeneous stress
   state $\sigma_{zz}=-\bar p$ in both bodies.
   NTS: small, mesh dependent error; mortar: exact (up to the penalty penetration).
2. **Consistency of the tangent:** comparison of $\mathbf K_c$ with finite differences of the
   contact force for a single contact element (warped facet, sliding).
3. **Quadratic convergence** of the Newton residual for a fixed active set.
4. **Hertz contact** (sphere or cylinder on a block) as qualitative comparison of the pressure
   distribution, with a coarse mesh only the tendency.
5. **Friction:** block on block, normal force and tangential push; stick up to $\mu N$, then slip,
   reaction force $= \mu N$.

---

## 10. Implementation plan for Simple-FEM-code

Stage 1: NTS 3D, frictionless (penalty) — **implemented**
- `src_FEM/contact/penalty_contact_nts3d.py`: `project_on_face`, `nts3d_kinematics`
  (projection, $\mathbf a_\alpha$, $m$, $h$, $\mathbf n$, $g_N$), `nts3d_element`
  (15×15 according to 5.4), `contact_nts3d` (search with bounding box filter, assembly);
  `contact_nts` branches to it for `ndm=3`.
- Master: `*SURFACE, TYPE=ELEMENT` with C3D8 faces `S1`..`S6`; slave: node surfaces or element
  surfaces (their nodes, also in 2D).
- Boundary of the master surface: slave nodes exactly above the outer edge would lose their
  projection due to round-off, and the slave body would be insufficiently supported. Facets with a
  projection in the interior are therefore preferred, and only if there is none, a facet enlarged
  by 2 % (in $\xi$) is accepted.
- A gap of exactly 0 is not active: with prescribed loads the slave body needs a support in the
  first step (small initial overlap or prescribed displacement).
- Friction in 3D gave an error message in this stage (see stage 3).
- Tests (`tests/test_contact_nts3d.py`): projection, force = gradient of the potential, tangent
  against FD (warped facet), 2D limit = `nts_element`, homogeneous solution for conforming meshes,
  equilibrium and quadratic convergence for non-conforming meshes, face orientation, example
  `examples/contact_nts_3d.inp`.
- Triangular master faces (C3D4, C3D10) — **implemented**: same formulas with the linear shape
  functions of the triangle ($\xi^1,\xi^2\ge0$, $\xi^1+\xi^2\le1$, $h_{\alpha\beta}=0$, tangent 12×12). A C3D10
  face is divided into 4 plane triangles (`linear_triangles`); the slave node then also acts on
  the mid-side nodes. Neighbouring triangles have different normals: a slave node close to their
  common edge can jump between them in every Newton iteration. It therefore stays on the triangle
  of the last iteration as long as its projection is inside of the triangle enlarged by 2 %
  (`keep_triangle`). Tests: `tests/test_tetrahedron_contact.py`, example `examples/contact_tet10_3d.inp`.

Stage 2: mortar contact 3D (penalty, frictionless) = the actual surface-to-surface contact — **implemented**
- `src_FEM/contact/penalty_contact_mortar3d.py`, input
  `*CONTACT PAIR, PENALTY=eps, TYPE=SURFACE TO SURFACE` (slave and master: element surfaces, the
  default remains NTS as in Abaqus).
- Formulation as in 6.1/6.4: weighted gap $\tilde g_j = \mathbf n_j\cdot\mathbf d_j$,
  $\mathbf d_j = \sum_l M_{jl}\mathbf x_l - \sum_k D_{jk}\mathbf x_k$, standard shape functions as
  weights, $A_j=\sum_k D_{jk}$, $p_j = \varepsilon\langle-\tilde g_j\rangle/A_j$.
  Residual = mortar force $\mathbf f = [-D,\;M]^T\mathbf z$, $\mathbf z_j = p_j\mathbf n_j$
  (as for Lagrange multipliers, not the gradient of $\Pi_c$).
- Segmentation: auxiliary plane of the slave facet, Sutherland–Hodgman clipping, fan
  triangulation, 7-point rule; projection of the integration points along the normal of the
  auxiliary plane onto the slave and master facet.
- Tangent: complete (option d of 6.5). $\partial D$, $\partial M$ per facet pair by complex step
  over all 24 coordinates at once (batch dimension, decisions of the clipping on the real part);
  $\partial\mathbf n_j$ likewise; the rest analytically (chain rule). The result is non-symmetric,
  quadratic convergence.
- Tests (`tests/test_contact_mortar3d.py`): D = M = mass matrix for identical facets, partition of
  the slave facet ($\sum_l M_{jl} = A_j$), complex step against FD, total tangent against FD
  (rotated, perturbed meshes), contact patch test with non-conforming meshes: mortar exact (error
  ~1e-15), NTS with the same penalty several percent error; example
  `examples/contact_mortar_3d.inp`.
- Open points: cost (assembly ~2× NTS due to the complex step), dual shape functions, edges of the
  slave surface without master coverage are only weighted partially (correct, but $A_j$ small),
  search with bounding boxes (brute force).
- Triangular faces (C3D4, C3D10) — **implemented**, all combinations with C3D8, also with friction.
  C3D4: same formulas with the linear shape functions. C3D10: with the quadratic shape functions as
  weights the corner nodes would have $A_j = \int N_j\,dA = 0$. Therefore every face is divided into
  4 plane triangles (`facets`), and different functions are used for pressure and displacement:
  $D_{jk} = \int W_j N^s_k\,dA$, $M_{jl} = \int W_j N^m_l\,dA$ with $W_j$ linear on every triangle
  ($A_j>0$) and the quadratic $N^s_k$, $N^m_l$ of the face. Because of $\sum_j W_j = 1$ a constant
  pressure gives the consistent nodal forces $p\int N^s_k\,dA$: the contact patch test is passed
  exactly. Overlap, projection and normals use the plane triangles; for a deformed (curved) face
  this is an approximation, the force equilibrium remains exact. Tests:
  `tests/test_tetrahedron_mortar.py`, examples
  `examples/contact_mortar_tet10_3d.inp` and `examples/contact_mortar_tet10_block_3d.inp`.

Stage 3: friction
- NTS 3D — **implemented** (`nts3d_friction` in `penalty_contact_nts3d.py`):
  anchor point $\boldsymbol\xi_0$ (convective coordinates on the master facet) as history,
  tangential gap as vector
  $\mathbf g_T = (\mathbf 1-\mathbf n\otimes\mathbf n)(\mathbf x_s-\mathbf x_m(\boldsymbol\xi_0))$
  with the normal at the current projection point; gradient $\mathbf G$ analytically (including the
  rotation of $\mathbf n$ and the motion of the projection point), term
  $\mathbf t\cdot\partial\mathbf G$ by complex step; radial return mapping in the tangent plane; new
  anchor point after slip from
  $\varepsilon_T\mathbf g_T(\boldsymbol\xi_0) = \mathbf t$ (local Newton iteration). Change of the
  facet: the material anchor point is projected onto the new facet. Stabilization as in 2D (stick
  tangent until the slip direction is confirmed, $\mathbf e\cdot\mathbf e_{prev}>0$, step length
  control).
- Experience: with prescribed loads and large increments the stick predictor shears flat blocks so
  much that nodes lift off; smaller increments (e.g. 10) solve this.
- Tests: $\mathbf G$ against FD, stick and slip tangent against FD, anchor point after the return
  mapping, full slip ($|\mathbf t| = \mu p$ at every node, resultant in the direction of the
  motion), stick, example `examples/contact_friction_3d.inp`.
- Mortar — **implemented** (`mortar_friction` in `penalty_contact_mortar3d.py`):
  objective weighted slip per slave node (Gitterle et al. 2010)
  $\tilde{\mathbf u}_j = \sum_l (M_{jl}-M^n_{jl})\mathbf x_l - \sum_k (D_{jk}-D^n_{jk})\mathbf x_k$
  ($D^n$, $M^n$: rows of the last converged increment, for a new contact those of the beginning of
  the increment, evaluated with the current positions: slip relative to the material points of the
  master; rigid body motions produce no slip).
  History: tangential traction $\mathbf t^n_j$ and the rows $D^n$, $M^n$. Trial traction
  $\mathbf t_{tr} = (\mathbf 1-\mathbf n_j\otimes\mathbf n_j)(\mathbf t^n_j + \varepsilon_T\tilde{\mathbf u}_j/A_j)$,
  return mapping as above; the traction vector $\mathbf z_j = p_j\mathbf n_j + \mathbf t_j$ is
  distributed by $D$, $M$. Consistent tangent (derivatives of $D$, $M$, $\mathbf n_j$, $A_j$ as in
  the frictionless case).
- Tests: tangent against FD (stick, slip), full slip ($|\mathbf t_j| = \mu p_j$, resultant
  $\mu F_N$ in the direction of the motion), stick; example
  `examples/contact_mortar_friction_3d.inp` (run time ~2 min, only read in the test).
- Observation: the normal load alone already produces tangential tractions because of the different
  lateral strain of the bodies; for $\mu=0.5$ the boundary nodes slip (partial slip).
- Open: run time (complex step per facet pair, Python loops).

Stage 4 (optional): augmented Lagrange (Uzawa) around the Newton solver for an accurate contact
condition without a large $\varepsilon_N$.

Output: gap, contact pressure and state (open/stick/slip) per slave node to the terminal and to the
`.vtu` file (`F_contact`, additionally `p_contact`).

---

## 11. References

- P. Wriggers: *Computational Contact Mechanics*, 2nd ed., Springer 2006 (kinematics, NTS 3D,
  linearization, friction).
- T.A. Laursen: *Computational Contact and Impact Mechanics*, Springer 2002 (mortar, variational
  inequalities).
- M.A. Puso, T.A. Laursen: A mortar segment-to-segment contact method for large
  deformation solid mechanics, CMAME 193 (2004).
- A. Popp, M.W. Gee, W.A. Wall: A finite deformation mortar contact formulation using a
  primal–dual active set strategy, IJNME 79 (2009); A. Popp et al., 3D version, IJNME 83 (2010).
- B.I. Wohlmuth: Variationally consistent discretization schemes and numerical algorithms
  for contact problems, Acta Numerica 20 (2011) (dual mortar shape functions).
- J.C. Simo, T.A. Laursen: An augmented Lagrangian treatment of contact problems involving
  friction, Computers & Structures 42 (1992).
