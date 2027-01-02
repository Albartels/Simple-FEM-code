# Heat sources: plastic dissipation and frictional work

This document describes where the two dissipative heat sources of the thermomechanical
models arise (equation and position in the code) and how they are assembled into the
first law of thermodynamics. Basics: [`thermomechanics.md`](thermomechanics.md)
(temperature dof, heat conduction), [`thermoplasticity.md`](thermoplasticity.md)
(material law), Section 2.8 of [`documentation.md`](documentation.md) (friction).

## 1. Overview

| | plastic dissipation | frictional work |
|---|---|---|
| arises in | volume $\Omega$ | contact surface $\Gamma_c$ |
| evaluated at | Gauss point | slave node |
| dissipation of the increment | $D^p=\sigma_y\,\Delta p$ (per volume) | $D^f=t\,\Delta g^{slip}=\mu p\,\lvert\Delta g^{slip}\rvert$ (work of the node) |
| irreversible variable (history) | plastic strain $\boldsymbol\varepsilon^p$, $p$ | anchor point $\xi_0$ |
| no dissipation for | elastic increment | sticking node |
| part converted to heat | $\eta$, `*INELASTIC HEAT FRACTION` | $\eta_f$, `*GAP HEAT GENERATION` |
| calculated in | material routine, called by the element | contact routine |
| assembled by | element loop, `assembly` | contact loop, `contact_nts`, `contact_nts3d`, `contact_mortar3d`, `contact_rigid` |
| global vector | `fdyn` | `fcont` |

Plastic dissipation is therefore an **element** contribution. The frictional work is **not**:
the element routines do not know the contact. Both meet only in the temperature rows of
the global residual.

Available: plastic dissipation for all continuum elements, frictional heat and heat
transfer for all contact types: 2D node-to-segment, 3D node-to-surface, 3D surface-to-surface
(mortar) and rigid surfaces in 2D and 3D. Without the keywords of Section 5 the contact
surfaces are insulated and the frictional work does not heat the bodies (a note is printed).

## 2. Equations

### 2.1 First law in the volume, heat flow on the contact surface

```math
\rho c\,\dot\theta=-\mathrm{div}\,\mathbf q+\eta\,\sigma_y\,\dot p
-3K\alpha\,\theta_{abs}\,\mathrm{tr}\,\dot{\boldsymbol\varepsilon}\quad\text{in }\Omega
```

The frictional work does not appear in this equation. It is the boundary condition of both
bodies on $\Gamma_c$ (heat flow per area into the slave and the master body):

```math
q_s=\beta\,\eta_f\,\mu p\,\lvert\dot g^{slip}\rvert-h_c(\theta_s-\theta_m),\qquad
q_m=(1-\beta)\,\eta_f\,\mu p\,\lvert\dot g^{slip}\rvert+h_c(\theta_s-\theta_m)
```

$\beta$: part of the heat flowing into the slave surface, $h_c$: conductance of the closed
contact. The sum $q_s+q_m$ is the complete frictional heat, nothing is lost in the
interface. The terms with $h_c$ only exchange heat between the bodies.

### 2.2 Weak form

```math
\int_\Omega\delta\theta\,\rho c\,\dot\theta\,dV
+\int_\Omega k\,\nabla\delta\theta\cdot\nabla\theta\,dV
=\underbrace{\int_\Omega\delta\theta\;\eta\,\sigma_y\,\dot p\,dV}_{\text{plastic dissipation}}
+\underbrace{\int_{\Gamma_c}(\delta\theta_s\,q_s+\delta\theta_m\,q_m)\,dA}_{\text{friction, heat transfer}}
+\dots
```

### 2.3 Plastic dissipation in the element

Gauss point, implicit Euler, for the residual of node $a$:

```math
D^p=\sigma_y(p_{n+1},\theta)\,\Delta p,\qquad
r^\theta_a\mathrel{+}=\int_{\Omega_e}N_a\,\frac{\eta\,D^p}{\Delta t}\,dV
```

Tangent (contributions to $\mathbf K=-\partial\mathbf r/\partial\mathbf u$, derivatives of
$D^p$: [`thermoplasticity.md`](thermoplasticity.md)):

```math
\mathbf K^{\theta u}_{ab}\mathrel{+}=-\int N_a\frac{\eta}{\Delta t}
\frac{\partial D^p}{\partial\boldsymbol\varepsilon}:\mathbf B_b\,dV,\qquad
K^{\theta\theta}_{ab}\mathrel{+}=-\int N_a\frac{\eta}{\Delta t}\frac{\partial D^p}{\partial\theta}N_b\,dV
```

### 2.4 Frictional work in the contact element

Contact element: slave node $s$ and the nodes 1, 2 of the master segment. Return mapping of
the friction (`friction.py`) with the tangential gap $g_T$ to the old anchor point and the
normal force $p=-\epsilon_N g_N$. For a slipping node the anchor point moves by

```math
\Delta g^{slip}=\Big(\lvert g_T\rvert-\frac{\mu p}{\epsilon_T}\Big)\,\mathrm{sign}(g_T),
\qquad D^f=\mu p\Big(\lvert g_T\rvert-\frac{\mu p}{\epsilon_T}\Big)\ge0
```

The elastic part $t^2/(2\epsilon_T)$ of the penalty regularization is stored, not
dissipated, as the elastic energy in plasticity. Heat flow into the nodes $[s,1,2]$:

```math
\begin{bmatrix}f_s\\f_1\\f_2\end{bmatrix}
=\frac{\eta_f D^f}{\Delta t}
\begin{bmatrix}\beta\\(1-\beta)(1-\xi)\\(1-\beta)\,\xi\end{bmatrix}
-h_cA_s(\theta_s-\theta_m)
\begin{bmatrix}1\\-(1-\xi)\\-\xi\end{bmatrix},\qquad
\theta_m=(1-\xi)\theta_1+\xi\,\theta_2
```

$D^f$ is a work (force times distance), therefore no integration over the area is necessary.
Only the conductance needs the area $A_s$ of the slave node (half of the adjacent
edges in the initial configuration, thickness 1).

Tangent with $s=\mathrm{sign}(g_T)$ and the vectors $\mathbf N$, $\mathbf T_0$, $\mathbf T$,
$\mathbf N_0$ of Sections 2.7 and 2.8 of `documentation.md`:

```math
\frac{\partial D^f}{\partial\mathbf u_c}=\mu p\,s\,\mathbf T_0
-\Big(\lvert g_T\rvert-\frac{2\mu p}{\epsilon_T}\Big)\mu\,\epsilon_N\mathbf N,\qquad
\frac{\partial\xi}{\partial\mathbf u_c}=\frac{\mathbf T}{l}+\frac{g_N}{l^2}\mathbf N_0
```

$\mathbf K^{\theta u}$ contains both derivatives ($\xi$ changes the distribution to the
master nodes), $\mathbf K^{\theta\theta}=h_cA_s\,\mathbf c\otimes\mathbf c$ with
$\mathbf c=[1,-(1-\xi),-\xi]$. Without a temperature dependent friction coefficient the
contact gives no block $\mathbf K^{u\theta}$.

**3D node-to-surface:** the same equations with the shape functions $N_a(\boldsymbol\xi)$ of the
master face (3 or 4 nodes, `C3D10` faces are divided into 4 triangles) instead of $1-\xi$
and $\xi$, and $\lvert g_T\rvert=\lVert\mathbf g_T\rVert$. The derivative of the
distribution is $\partial N_a/\partial\mathbf u_c=N_{a,\alpha}\mathbf D^\alpha$ with the movement
$d\xi^\alpha=\mathbf D^\alpha\cdot d\mathbf u_c$ of the projection point (see
[`contact_3d_surface_to_surface.md`](contact_3d_surface_to_surface.md)). The area $A_s$ is 1/4
(quadrilateral) or 1/3 (triangle) of the adjacent faces.

**3D surface-to-surface (mortar):** the friction law contains tractions and weighted gaps. With
the coupling matrices $D_{jk}$ (slave), $M_{jl}$ (master), the area $A_j=\sum_kD_{jk}$, the contact
pressure $p_j$ and $q_j=\lVert\mathbf t^{tr}_j\rVert/\epsilon_T$ of slave node $j$:

```math
D^f_j=A_j\,\mu p_j\Big(q_j-\frac{\mu p_j}{\epsilon_T}\Big),\qquad
\Delta\Theta_j=\sum_kD_{jk}\theta_k-\sum_lM_{jl}\theta_l
```

```math
f_k=\sum_j\frac{D_{jk}}{A_j}\Big(\beta\,\frac{\eta_fD^f_j}{\Delta t}-h_c\Delta\Theta_j\Big),\qquad
f_l=\sum_j\frac{M_{jl}}{A_j}\Big((1-\beta)\frac{\eta_fD^f_j}{\Delta t}+h_c\Delta\Theta_j\Big)
```

The heat is distributed with the same matrices as the contact traction. Because of
$\sum_kD_{jk}=\sum_lM_{jl}=A_j$ no heat is lost. The tangent contains the derivatives of $D_{jk}$,
$M_{jl}$, $A_j$ and $D^f_j$.

**Rigid surfaces** (plane, circle, sphere): the rigid body has no temperature dofs, but a
constant temperature $\theta_R$. Only the slave node gets heat, the rest flows into the
rigid body and leaves the model:

```math
f_s=\beta\,\frac{\eta_f D^f}{\Delta t}-h_cA_s(\theta_s-\theta_R)
```

$D^f$ is the same equation with $\lvert g_T\rvert=\lVert\mathbf g_T\rVert$ (vector in the
tangent plane). If all the frictional heat shall stay in the deformable body: $\beta=1$.

**Steady state:** both dissipations are rates and are neglected (`dt=None`). The conductance
remains active.

## 3. Assembly

One Newton iteration in `FEM.py`:

```
assembly(...)                                       element loop
  element_thermoplastic(...)                          per element
    j2_thermo_material(...)  -> sig, D^p, dD^p          per Gauss point
    fdyne[theta] += N_a eta D^p/dt dV                   + heat capacity
    finte[theta] -= k grad N_a . grad theta dV          heat conduction
    Ke (uu, ut, tu, tt)
  fint, fdyn, K  +=  finte, fdyne, Ke                 scatter with edof

contact_nts(...)                                    contact loop (slave nodes)
    nts_friction(...)            -> t, new anchor       mechanical part
    frictional_dissipation(...)  -> D^f, dD^f
    heat_element(...)            -> f_s, f_1, f_2, K_tu, K_tt
  fcont[theta of s,1,2], K  +=  ...                   directly, without elements

rsd = fint + fvol + fsur + fdyn + fcont             the sources meet here
K du = rsd
```

Temperature row of a node $A$ on the contact surface:

```math
r^\theta_A=\underbrace{\sum_e\big(\text{conduction}+\text{heat capacity}
+\text{plastic dissipation}\big)_e}_{\texttt{fint}+\texttt{fdyn}}
+\underbrace{\sum_{\text{contact elements}}f_A}_{\texttt{fcont}}
+\underbrace{Q_A}_{\texttt{fsur}}=0
```

An element notices the friction only indirectly: the temperature of its nodes rises and the
heat is conducted into the body. For inner nodes the contact term is zero.

With `ndf = 3` the dof of the temperature of node $A$ is $3(A-1)+2$ (0-based), for the
elements and for the contact. The contact adds a 9x9 matrix with the order
$[\mathbf u_s,\mathbf u_1,\mathbf u_2,\theta_s,\theta_1,\theta_2]$.

**History:** $D^p$ and $D^f$ are calculated in every iteration from the last converged
state. After convergence `statVar0` (plastic strain, plastic work) and the anchor points
and `contact.friction_work` are updated. An increment repeated by a cutback starts from
the old state, no heat is counted twice.

## 4. Positions in the code

| Plastic dissipation | Position |
|---|---|
| Return mapping, $D^p$ and its derivatives | [`j2_thermo_material.py:33`](../src_FEM/element/j2_thermo_material.py#L33) |
| Call in the element (Voigt version: `element_thermoplastic_voigt.py`) | [`element_thermoplastic.py:98`](../src_FEM/element/element_thermoplastic.py#L98) |
| Factor $\eta/\Delta t$ | [`element_thermoplastic.py:66`](../src_FEM/element/element_thermoplastic.py#L66) |
| Residual: heat capacity and dissipation | [`element_thermoplastic.py:116`](../src_FEM/element/element_thermoplastic.py#L116) |
| $\mathbf K^{\theta u}$, $\mathbf K^{\theta\theta}$ | [`element_thermoplastic.py:124`](../src_FEM/element/element_thermoplastic.py#L124), [`element_thermoplastic.py:126`](../src_FEM/element/element_thermoplastic.py#L126) |
| Scatter into `fdyn`, `K` | [`assembly.py:145`](../src_FEM/main/assembly.py#L145), [`assembly.py:148`](../src_FEM/main/assembly.py#L148) |
| Commit of the history | [`FEM.py:489`](../FEM.py#L489) |

| Frictional work | Position |
|---|---|
| Return mapping, friction force, new anchor point | [`friction.py:82`](../src_FEM/contact/friction.py#L82) |
| $D^f$ and $\partial D^f/\partial\mathbf u_c$ | [`contact_heat.py:75`](../src_FEM/contact/contact_heat.py#L75) |
| Heat flow vector, $\mathbf K^{\theta u}$, $\mathbf K^{\theta\theta}$ | [`contact_heat.py:99`](../src_FEM/contact/contact_heat.py#L99) |
| Rigid surfaces: $D^f$, call | [`contact_heat.py:84`](../src_FEM/contact/contact_heat.py#L84), [`penalty_contact_rigid.py:142`](../src_FEM/contact/penalty_contact_rigid.py#L142) |
| 3D node-to-surface: $D^f$, call | [`penalty_contact_nts3d.py:189`](../src_FEM/contact/penalty_contact_nts3d.py#L189), [`penalty_contact_nts3d.py:476`](../src_FEM/contact/penalty_contact_nts3d.py#L476) |
| 3D surface-to-surface: $D^f$, heat flow | [`penalty_contact_mortar3d.py:423`](../src_FEM/contact/penalty_contact_mortar3d.py#L423), [`penalty_contact_mortar3d.py:427`](../src_FEM/contact/penalty_contact_mortar3d.py#L427) |
| Call, factor $\eta_f/\Delta t$ | [`penalty_contact_nts.py:153`](../src_FEM/contact/penalty_contact_nts.py#L153), [`penalty_contact_nts.py:161`](../src_FEM/contact/penalty_contact_nts.py#L161) |
| Adding to `fcont`, `K` | [`penalty_contact_nts.py:166`](../src_FEM/contact/penalty_contact_nts.py#L166), [`penalty_contact_nts.py:170`](../src_FEM/contact/penalty_contact_nts.py#L170) |
| Commit (anchor point, `friction_work`) | [`friction.py:175`](../src_FEM/contact/friction.py#L175) |
| Area of the slave nodes | [`read_inp.py:1816`](../src_FEM/main/read_inp.py#L1816) |

| Both | Position |
|---|---|
| Element loop, contact loop | [`FEM.py:365`](../FEM.py#L365), [`FEM.py:377`](../FEM.py#L377) |
| Sum of the residual | [`FEM.py:396`](../FEM.py#L396) |

## 5. Input

```
*SURFACE INTERACTION, NAME=DRY
*FRICTION
0.3
*GAP HEAT GENERATION
1.0, 0.5
*GAP CONDUCTANCE
10.
*CONTACT PAIR, PENALTY=1e6, INTERACTION=DRY
SLAVE, MASTER
```

| Keyword | Meaning |
|---|---|
| `*GAP HEAT GENERATION` | $\eta_f$ (default 1), $\beta$ (default 0.5). Without this keyword there is no frictional heat (unlike Abaqus) |
| `*GAP CONDUCTANCE` | $h_c$ in mW/(mm² K), constant for closed contact, 0 for an open gap. Without it there is no heat transfer |
| `*RIGID SURFACE, ..., TEMPERATURE=` | constant temperature $\theta_R$ of the rigid body, required for `*GAP CONDUCTANCE` |

`*GAP CONDUCTANCE` can also be used without friction. The terminal output contains the heat
flow into every slave node and the total dissipated work of the friction.

## 6. Example and verification

`examples/friction_heat_2d.inp` (generated by `generate_friction_heat_example.py`, run time
about half a minute): a steel block (width 10 mm) is pressed with 500 N/mm onto a foundation and
moved by 20 mm with 100 mm/s, $\mu=0.3$. The dissipated work is 2999.4 N mm (per mm
thickness: friction force 150 N/mm times 20 mm = 3000).

Temperatures at the end for different conductances ($\beta=0.5$):

| $h_c$ in mW/(mm² K) | 0 (example file) | 10 | 1000 |
|---|---|---|---|
| block, mean value of the contact surface | 47.9 | 45.6 | 40.5 |
| block, maximum | 67.8 | 58.8 | 44.4 |
| foundation, maximum | 38.2 | 39.9 | 44.4 |

The block is always heated at the same surface, the foundation only for a short time at
every position. Without conductance the distribution is given by $\beta$ alone, with a large
conductance both surfaces have nearly the same temperature.

`examples/friction_heat_3d.inp` (run time about 1 minute) is the same problem in 3D: block
10 x 6 x 8 mm, sliding distance 10 mm, surface-to-surface contact. The stored heat is equal to
the frictional work (9.0 J):

| | surface-to-surface (example file) | node-to-surface | half space |
|---|---|---|---|
| mean temperature of the contact surface of the block | 39.40 | 39.40 | 39.92 |
| maximum temperature | 56.2 | 61.9 | |

The mean value is given by the energy balance. The maximum at the edge of the block depends
on the distribution of the contact pressure and therefore on the contact formulation and
the mesh.

| Test (`tests/test_friction_heat.py`) | Result |
|---|---|
| Contact stiffness, all blocks, stick and slip in both directions, transient and steady state, with and without conductance, against central differences | agree (tolerance 1e-6) |
| Mean surface temperature of the block, solution for the half space $20+2q\sqrt{at/\pi}/k$ | example: 47.92 (48.17); test with 10 mm: within 2 % |
| Energy balance: stored heat = $\eta_f$ · frictional work, for different $\beta$ and $h_c$ | tolerance 1e-6 |
| Rigid plane, 2D and 3D: stored heat = $\beta\,\eta_f$ · frictional work; resistances $1/h_c+L/k$ in series | tolerance 1e-6 |
| Rigid plane, circle, sphere: contact stiffness against central differences | agree (tolerance 1e-6) |
| 3D node-to-surface: contact stiffness (triangle, quadrilateral) against central differences | agree (tolerance 1e-6) |
| 3D node-to-surface, `C3D8`, `C3D4`, `C3D10`: stored heat = $\eta_f$ · frictional work | tolerance 1e-5 |
| 3D surface-to-surface: contact stiffness (`C3D8`, `C3D4`, `C3D10` faces) | agree (tolerance 1e-5) |
| 3D surface-to-surface, `C3D8`, `C3D4`, `C3D10`: stored heat = $\eta_f$ · frictional work | tolerance 1e-5 |
| 3D, both contact types: thermal resistances in series | agree (1e-5 K) |
| Both sources: stored heat = $\eta_f$ · frictional work + $\eta$ · plastic work | tolerance 1e-6 |
| Conductance: thermal resistances in series | tolerance 1e-6 |
| Mechanical energy balance (`check_friction_heat.py`): external work = elastic + penalty energy + frictional work | error about 0.1 % of the frictional work or less |

## 7. Notes

- Sliding together with plasticity: use `*STEP, EXTRAPOLATION=LINEAR`. Without it the
  Newton iteration starts from the last converged state with sticking contact. The
  displacement of the increment is then first a large shear deformation of the body, which
  gives large plastic strains in the first iteration, and only increments of 1-2 µm
  converged. With the extrapolation increments of 0.5 mm converge:

  | sliding 0.1 mm, plastic block | iterations | cutbacks |
  |---|---|---|
  | `EXTRAPOLATION=NO` | 1469 | 33 |
  | `EXTRAPOLATION=LINEAR` | 142 | 2 |

  The first increment of a step cannot be extrapolated, there the automatic cutback
  reduces the increment.
- The conductance changes suddenly when the contact opens or closes. If a node changes its
  state in every iteration, smaller increments help.
- 3D node-to-surface contact: slave nodes exactly on an edge between two quadrilateral master
  faces can jump between the faces in every iteration (no convergence, also without heat).
  Shift the mesh slightly or use the surface-to-surface contact.
- In two-sided contact (both bodies slave and master) the contact is enforced twice. The
  frictional heat is then the sum of both pairs.
- Not included: pressure dependent conductance, temperature dependent friction coefficient,
  heat transfer over an open gap, a changing temperature of rigid bodies.
