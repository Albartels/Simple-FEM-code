# Simple-FEM-code

### A simple Finite Element Code for testing material routines and material models
The purpose of this Finite Element program is a have a simple Python-based enviroment for testing and demonstrating material models. The code is written in a generalized form such that even coupled problems like thermo-mechanics or magneto-mechanics can be included. However, also non-linearities in material evaluation laws can be included. This code is therefore not restricted to pure static problems. It can be extended also to dynamics or other field problems. In this version the FEM program accounts on simple Hookian material behavior in small strain theory.

### Restrictions of the Finite Element Code
Although its generalized program setup, the material behavior is restricted to small strain theory and Hookian material behavior. Contact mechanics is included in a simple form: penalty contact (frictionless or with Coulomb friction) with a rigid body or between two deformable bodies in 2D (see below). 

### Running the code
The following Finite Element code is written in Python. For execution of the program the standard module numpy and the visualization toolkit vtk are required. The boundary value problem is read from an input file:

```
python FEM.py examples/truss_1d.inp
python FEM.py examples/L_shape_plane_strain.inp
python FEM.py examples/beam_3d.inp
python FEM.py examples/contact_nts_2d.inp
python FEM.py examples/beam_3d.inp --output-dir beam_results
python FEM.py -h
```

The input file is a required argument. In Anaconda-Spyder it is given under Run -> Configuration per file -> Command line options. The output is written in vtk format (`.vtu`) into the folder `results` (or the folder given by `--output-dir`), which can be read with the visualization program Paraview. Displacements and forces are also printed to the terminal.

### Input format
The input files use a subset of the Abaqus input format (`.inp`), which is read by `src_FEM/main/read_inp.py`. Lines starting with `**` are comments, keywords start with `*`, data lines are comma separated. Node and element numbers can be arbitrary, they are renumbered internally. A short example (one plane strain element):

```
*HEADING
one plane strain element under tension
*NODE
1, 0., 0.
2, 1., 0.
3, 1., 1.
4, 0., 1.
*ELEMENT, TYPE=CPE4, ELSET=ALL
1, 1, 2, 3, 4
*NSET, NSET=LEFT
1, 4
*NSET, NSET=RIGHT
2, 3
*MATERIAL, NAME=STEEL
*ELASTIC
1000., 0.3
*SOLID SECTION, ELSET=ALL, MATERIAL=STEEL
*BOUNDARY
LEFT, 1, 1
1, 2, 2
*AMPLITUDE, NAME=RAMP
0., 0., 1., 1.
*STEP, INC=10
*STATIC
0.1, 1.0
*SOLVER CONTROLS
10, 1e-7
*CLOAD, AMPLITUDE=RAMP
RIGHT, 1, 50.
*END STEP
```

Supported keywords:

| Keyword | Data lines |
|---|---|
| `*HEADING` | title |
| `*INCLUDE, INPUT=file` | (includes another file) |
| `*NODE [, NSET=name]` | node, x [, y [, z]] |
| `*ELEMENT, TYPE=type [, ELSET=name]` | element, node_1, ..., node_nen |
| `*NSET, NSET=name [, GENERATE]` | nodes / node sets, or start, end, increment |
| `*ELSET, ELSET=name [, GENERATE]` | elements / element sets, or start, end, increment |
| `*MATERIAL, NAME=name` | |
| `*ELASTIC` | E [, nu] |
| `*SOLID SECTION, ELSET=name, MATERIAL=name` | cross section area (only truss elements) |
| `*AMPLITUDE, NAME=name` | t1, a1, t2, a2, ... (load curve) |
| `*STEP [, INC=n] [, NAME=name]` | (n: maximum number of increments, default max(100, period/dt); when it is reached, the step ends) |
| `*STATIC [, DIRECT]` | initial time increment, time period [, minimum time increment [, maximum time increment]] |
| `*SOLVER CONTROLS` | maximum number of iterations, tolerance (not an Abaqus keyword; also for the following steps) |
| `*BOUNDARY [, AMPLITUDE=name] [, OP=MOD/NEW]` | node/nset, first dof [, last dof [, value]] or node/nset, ENCASTRE/PINNED |
| `*CLOAD [, AMPLITUDE=name] [, OP=MOD/NEW]` | node/nset, dof, value |
| `*DLOAD [, AMPLITUDE=name]` | elset, BX/BY/BZ, value (body force, only model data or first step) |
| `*END STEP` | |

Element types: `T1D2` (2-node truss in 1D, not an Abaqus type), `CPE4` (4-node plane strain), `C3D8` (8-node hexahedron). Only one element type per model is supported. In each step the prescribed displacements and loads are scaled with one load curve: the amplitude referenced in the step, otherwise (models with one step) the only defined amplitude, otherwise a linear ramp over the step time (see *Several steps*). The keywords for contact, tie constraints and couplings are described below.

#### Automatic incrementation (cutback)
If the Newton iteration of an increment does not converge within the maximum number of iterations (`*SOLVER CONTROLS`), the increment is repeated from the last converged state with half the time increment (cutback); the displacements, the state variables and the friction history of the failed attempt are discarded. With contact, an error of the linear solver (singular system, e.g. a contact which is not closed yet) is treated in the same way; without contact it is an error of the model and the analysis stops. After two increments with fast convergence (at most half the maximum number of iterations) the time increment is increased by the factor 1.5 up to the maximum time increment. The analysis stops with an error, if the time increment gets smaller than the minimum time increment.

Defaults: minimum time increment `min(dt, 1e-5*period)` (as in Abaqus), maximum time increment = initial time increment (in Abaqus: the time period). Hence without convergence problems the increments are the same as with fixed time increments. `*STATIC, DIRECT`: fixed time increments, the analysis stops with an error without convergence. If the maximum number of increments `INC` is reached before the end of the time period, the step ends (warning after cutbacks: increase `INC`). `fem(..., return_all=True)` returns the reached time, the number of increments and of cutbacks.

#### Several steps
A model can consist of several steps (`*STEP ... *END STEP`), e.g. first pressing a body onto a surface and then sliding it. The rules follow Abaqus:

- Boundary conditions, nodal loads and translations of rigid surfaces remain active in the following steps with their final values, until they are redefined. A redefined value is ramped from the value at the beginning of the step to the new value; with `AMPLITUDE=name` it is `a(t)*value` (step time `t`), as in Abaqus.
- A boundary condition on a dof that was free so far starts at its current displacement.
- `*BOUNDARY, OP=NEW` removes the boundary conditions of the previous steps (the dofs are free at the beginning of the step; boundary conditions of the model data remain). `*CLOAD, OP=NEW` ramps the loads of the previous steps down to zero.
- Every step has its own `*STATIC` (time incrementation, cutbacks) and `INC`; `*SOLVER CONTROLS` also holds for the following steps. The body force (`*DLOAD`) acts constantly and is only allowed in the model data or the first step.
- The state (displacements, state variables, friction history) is carried over from step to step. The time in the output is the total time, the .vtu files are numbered over all steps. `fem(..., return_all=True)` returns in `'steps'` the results at the end of every step.

The steps describe the load history; they are not a staggered scheme: every increment is solved monolithically (Newton for displacements and contact together).

### Examples
In the folder `examples` the following boundary value problems are provided:

| Input file | Description |
|---|---|
| `truss_1d.inp` | 1D truss, clamped on one side, force at the other end |
| `L_shape_plane_strain.inp` | 2D plane strain example of a L-shape with 3 elements |
| `beam_3d.inp` | 3D beam, clamped on one side, prescribed displacement at the other end |
| `contact_truss_1d.inp` | 1D truss pressed against a rigid wall (analytical solution in the file header) |
| `contact_block_2d.inp` | 2D block pushed by a moving rigid plane |
| `contact_indenter_2d.inp` | rigid half circle pressed into an elastic rectangular block |
| `contact_nts_2d.inp` | elastic block pressed onto an elastic foundation, node-to-segment contact with non-matching meshes |
| `tie_2d.inp` | line tie (2D): two non-matching meshes coupled by a tie constraint, patch test |
| `tie_3d.inp` | surface tie (3D): two non-matching hexahedral meshes coupled by a tie constraint, patch test |
| `coupling_2d.inp` | cantilever clamped by a kinematic coupling (RBE2) and loaded by a distributing coupling (RBE3) with force and moment |
| `coupling_3d.inp` | beam with a rigid end plate (RBE2, prescribed twist) and a load introduced by an offset bracket (RBE3) |
| `tie_contact_coupling_2d.inp` | three bodies: A and B tied (non-matching meshes), C pressed onto both by a distributing coupling (RBE3) with node-to-segment contact |
| `contact_cutback_2d.inp` | as `contact_nts_2d.inp`, but pushed sideways: increment 3 does not converge, cutback of the time increment and increase afterwards |
| `tie_contact_coupling_2pairs_2d.inp` | as `tie_contact_coupling_2d.inp`, but with two contact pairs (C on A, C on B): identical result |
| `contact_friction_2d.inp` | elastic block pressed onto an elastic foundation and pushed sideways: node-to-segment contact with Coulomb friction (stick and slip) |
| `contact_press_slide_2d.inp` | as `contact_friction_2d.inp`, but in two steps: PRESS (all contact nodes stick), then SLIDE (all nodes slip, `|F_T| = mu F_N`) |

Own boundary value problems can be defined in the same way.

### Penalty contact
Penalty contact, frictionless or with Coulomb friction (small strain setting, contact kinematics evaluated in the current configuration `x = X + u`) is implemented in `src_FEM/contact`. For every slave node the normal gap `g` and the outward normal `n` of the master surface are evaluated; for `g < 0` the contact force `-eps*g*n` is added to the residual and the consistent contact stiffness to the tangent matrix. The contact forces are written to the terminal and to the .vtu output (`F_contact`).

Input (several contact pairs are possible):

| Keyword | Data lines |
|---|---|
| `*SURFACE, NAME=name, TYPE=NODE` | nodes / node sets (slave surface) |
| `*SURFACE, NAME=name, TYPE=ELEMENT` | element / element set, face `S1`..`S4` (master surface of a deformable body, CPE4: `S1`=n1-n2, `S2`=n2-n3, `S3`=n3-n4, `S4`=n4-n1) |
| `*RIGID SURFACE, NAME=name, TYPE=PLANE` | point x, y [, z] / outward normal nx, ny [, nz] (not an Abaqus keyword) |
| `*RIGID SURFACE, NAME=name, TYPE=CIRCLE` | center x, y [, z] / radius / optional: direction of the half circle (not an Abaqus keyword) |
| `*CONTACT PAIR, PENALTY=eps [, INTERACTION=name]` | slave surface, master surface (without `INTERACTION`: frictionless) |
| `*SURFACE INTERACTION, NAME=name` | no data lines, followed by `*FRICTION` |
| `*FRICTION [, PENALTY=eps_T]` | friction coefficient mu (Coulomb); `PENALTY`: tangential penalty parameter (not an Abaqus parameter, default: penalty of the contact pair) |
| `*BOUNDARY` (in the step) | rigid surface, first dof [, last dof [, value]]: translation of the rigid surface |

Several contact pairs: one data line per pair (or several `*CONTACT PAIR` blocks, each with its own penalty). Every pair adds its contact forces and stiffness; the forces of each pair are written separately to the terminal (`F_contact` in the .vtu file is the sum of all pairs). With several pairs the rigid surfaces are written to `<name>rigid_<surface>_<step>.vtp`. A node may be slave in several pairs (e.g. a body lying on two other bodies, `examples/tie_contact_coupling_2pairs_2d.inp`). Not possible (error message): the same pair twice, a slave surface which is not of `TYPE=NODE`, nodes which are slave and master of the same pair (self contact). Two-sided contact (each body is slave and master in one of two pairs) gives a warning: the contact is enforced twice and the node-to-segment contact can lock.

#### Contact with a rigid body
`src_FEM/contact/penalty_contact_rigid.py`: the rigid body is a plane (1D: point, 2D: line, 3D: plane) with gap `g = (x - X_R) . n`, or a circle (2D) / sphere (3D) with gap `g = |x - c| - R`, optionally restricted to a half circle. The rigid body is translated by the values of `*BOUNDARY`, scaled by the load curve. Its current position is written to `<name>rigid_<step>.vtp`, which can be loaded together with the .vtu files in Paraview.

#### Node-to-segment contact between deformable bodies (2D)
`src_FEM/contact/penalty_contact_nts.py`: slave nodes are projected onto linear master segments (element faces of the master surface); for `0 <= xi <= 1` and `g < 0` the contact force acts on the slave node and the two master nodes, together with the consistent tangent (including the terms from the rotation of the master segment). A global (brute force) search is used, which is sufficient for small examples.

#### Coulomb friction
`src_FEM/contact/friction.py`, for the rigid plane/circle (2D, 3D) and the node-to-segment contact (2D). Penalty regularized Coulomb law, analogous to elasto-plasticity: every slave node in contact has an anchor (stick) point on the master surface (NTS: convective coordinate on the master segment, rigid body: point fixed to the rigid body). With the tangential gap `g_T` to the anchor point the trial force is `t_tr = eps_T g_T`; for `|t_tr| <= mu p` (`p = -eps g_N`) the node sticks, otherwise it slips with `t = mu p t_tr/|t_tr|` (return mapping) and the anchor point is moved. The anchor points are history variables: they are updated only after convergence of an increment (friction is path dependent, the result depends on the load increments).

The tangent is consistent (non-symmetric for slip; the NTS tangent includes the rotation and stretching of the master segment). As the stick/slip switch is non-smooth, the Newton iteration is stabilized: the slip tangent (no tangential stiffness) is used only for nodes which slipped in the same direction already in the last iteration, otherwise the stick tangent; and the Newton step is shortened if a slipping node would jump over its (very narrow) stick region into the opposite slip direction. The solution is not changed by this. The contact output shows the state (`open`, `stick`, `slip`) and the tangential force of every slave node.

Not possible (error message): friction in 1D, a negative friction coefficient, `*FRICTION, ROUGH`, tables (slip rate, pressure or temperature dependence), other `*FRICTION` parameters, an undefined interaction.

### Tie constraints (master-slave coupling of nodes)
Independently meshed parts can be coupled with tie constraints, comparable to `*TIE` in Abaqus (`src_FEM/main/tie_constraint.py`). The slave dofs are expressed by the master dofs, `u_s = C u_m`, and eliminated from the system of equations with the transformation `u = T u_I`, i.e. `(T^T K T) du_I = T^T r` (`src_FEM/main/solve.py`).

| `TYPE=` | Coupling coefficients `C` |
|---|---|
| `SURFACE TO SURFACE` (default) | mortar method: `C = D^-1 M` with `D_ij = int N^s_i N^s_j dA`, `M_ik = int N^s_i N^m_k dA`, integrated over the overlap of slave and master facets. Passes the patch test also for non-matching meshes. |
| `NODE TO SURFACE` | every slave node is projected onto the master, `C` are the master shape functions at the projection point |

Input:

| Keyword | Data lines |
|---|---|
| `*SURFACE, NAME=name, TYPE=ELEMENT` | element / element set, face (master and slave surface; CPE4: `S1`..`S4`, C3D8: `S1`=n1-n2-n3-n4, `S2`=n5-n8-n7-n6, `S3`=n1-n5-n6-n2, `S4`=n2-n6-n7-n3, `S5`=n3-n7-n8-n4, `S6`=n4-n8-n5-n1) |
| `*SURFACE, NAME=name, TYPE=NODE` | nodes / node sets (slave surface, always node-to-surface) |
| `*TIE, NAME=name [, TYPE=SURFACE TO SURFACE \| NODE TO SURFACE] [, ADJUST=YES \| NO] [, POSITION TOLERANCE=x]` | slave surface, master surface |

In 2D the master is a line (element edges), in 3D a surface (element faces). As in Abaqus, `ADJUST=YES` (default) moves the slave nodes onto the master surface, slave nodes farther away than the position tolerance (default: 5% of the typical master facet size) are not tied, and the coarser mesh should be chosen as master. Slave dofs with a Dirichlet condition are removed from the tie (overconstraint), chained ties are resolved. The constraint forces are written to the terminal and to the .vtu output (`F_constraint`). A line tie in 3D (e.g. along an edge) is available via the Python interface (`type='line'`).

### Couplings: kinematic (RBE2) and distributing (RBE3)
A reference node (RP) is coupled to the nodes of a surface, comparable to `*COUPLING` in Abaqus (`src_FEM/main/coupling_constraint.py`). The couplings are linear constraints `u_s = C u_m` as well and are eliminated together with the ties. The reference node gets additional rotational dofs (2D: dof 6, 3D: dofs 4-6), which are appended to the global dof vector; only the rotational dofs selected in the coupling are created. They can be used in `*BOUNDARY` (prescribed rotation) and `*CLOAD` (moment).

| Coupling | Constraint | dependent |
|---|---|---|
| `*KINEMATIC` (RBE2) | `u_i = u_R + theta_R x (X_i - X_R)`: the surface follows the rigid body motion of the RP | coupling nodes |
| `*DISTRIBUTING` (RBE3) | `u_R = sum w_i u_i + theta_R x (X_R - X_c)`, `theta_R = J^-1 sum w_i r_i x u_i`: the RP moves with the weighted average, forces/moments at the RP are distributed statically equivalent (no additional stiffness) | reference node |

| Keyword | Data lines |
|---|---|
| `*COUPLING, CONSTRAINT NAME=name, REF NODE=node\|nset, SURFACE=surface [, INFLUENCE RADIUS=r]` | (followed by `*KINEMATIC` or `*DISTRIBUTING`) |
| `*KINEMATIC` | optional: first dof [, last dof] (default: all dofs; 2D: 1, 2, 6, 3D: 1-6) |
| `*DISTRIBUTING [, WEIGHTING METHOD=UNIFORM\|LINEAR\|QUADRATIC\|CUBIC]` | optional: first dof [, last dof] |

The surface can be an element surface (weights include the tributary area of the nodes) or a node surface. Constraints which are not possible stop with an error message, e.g.:
* boundary condition at the reference node of a distributing coupling (the RP is the dependent node, this would require Lagrange multipliers) or on a coupling node of a kinematic coupling
* a node which is dependent in two constraints (tie and/or couplings), cyclic constraints
* rotational dofs without translational dofs (kinematic), undefined rotations of a distributing coupling (all coupling nodes on one line), dofs that do not exist (e.g. dof 3 in 2D, a moment on a rotation which is not coupled)
* `*COUPLING` without `*KINEMATIC`/`*DISTRIBUTING`, unsupported parameters (e.g. `ORIENTATION`, `COUPLING=STRUCTURAL`), couplings in 1D
* dofs without stiffness (e.g. a dof of the reference node which is not coupled and not supported) and singular systems

The displacements, rotations and forces/moments (load + reaction) of the reference nodes are written to the terminal, the rotations also to the .vtu output (`Rotation`).

### Tests
`python -m pytest tests` (tie constraints, couplings, error messages, input format, all examples and a three-body test combining tie, contact and distributing coupling, several contact pairs, friction, automatic incrementation, several steps incl. press-then-slide).

