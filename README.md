# Simple-FEM-code

### A simple Finite Element Code for testing material routines and material models
The purpose of this Finite Element program is a have a simple Python-based enviroment for testing and demonstrating material models. The code is written in a generalized form such that even coupled problems like thermo-mechanics or magneto-mechanics can be included. However, also non-linearities in material evaluation laws can be included. This code is therefore not restricted to pure static problems. It can be extended also to dynamics or other field problems. In this version the FEM program accounts on Hookian material behavior and J2 plasticity with multilinear isotropic hardening in small strain theory, optionally coupled with heat conduction (thermomechanics, thermoplasticity with plastic dissipation).

The theory and code documentation (continuum mechanics with contact, finite element discretization and assembly, positions in the code) is given in [`docs/documentation.md`](docs/documentation.md) (Markdown, with links to the code) and [`docs/documentation.pdf`](docs/documentation.pdf) (PDF). The LaTeX source is `docs/documentation.tex` with one file per chapter in `docs/sections/`; build it with `cd docs && pdflatex documentation.tex && pdflatex documentation.tex`.

### Restrictions of the Finite Element Code
Although its generalized program setup, the material behavior is restricted to small strain theory with Hookian or elasto-plastic (J2) material behavior. Contact mechanics is included in a simple form: penalty contact (frictionless or with Coulomb friction) with a rigid body or between two deformable bodies in 2D, and frictionless node-to-surface and surface-to-surface (mortar) contact between deformable bodies in 3D (see below). 

### Running the code
The following Finite Element code is written in Python. For execution of the program the standard modules numpy and scipy (sparse matrices, sparse direct solver) and the visualization toolkit vtk are required. The boundary value problem is read from an input file:

```
python FEM.py examples/truss_1d.inp
python FEM.py examples/truss_3d.inp
python FEM.py examples/L_shape_plane_strain.inp
python FEM.py examples/beam_3d.inp
python FEM.py examples/contact_nts_2d.inp
python FEM.py examples/beam_3d.inp --output-dir beam_results
python FEM.py examples/beam_3d.inp --solver pardiso --cores 4
python FEM.py -h
```

The input file is a required argument. In Anaconda-Spyder it is given under Run -> Configuration per file -> Command line options. The output is written in vtk format (`.vtu`) into the folder `results` (or the folder given by `--output-dir`), which can be read with the visualization program Paraview. Displacements and forces are also printed to the terminal.

### Linear solver and number of cores
The linear system of equations is solved with a direct sparse solver (`src_FEM/main/solve.py`). Two solvers are available:

| Solver | Cores | Installation |
|---|---|---|
| SuperLU | 1 | part of scipy |
| PARDISO (Intel MKL) | several | optional, `pip install pypardiso`, only for Intel/AMD processors (not for Macs with Apple chip) |

Possible calls:

```
python FEM.py model.inp                              # auto: PARDISO if installed, otherwise SuperLU
python FEM.py model.inp --solver superlu             # SuperLU, one core
python FEM.py model.inp --solver pardiso             # PARDISO, all cores
python FEM.py model.inp --solver pardiso --cores 4   # PARDISO, 4 cores
```

The same in Python: `fem('model.inp', solver='pardiso', cores=4)`. Without `--solver` the environment variable `FEM_SOLVER` (`auto`, `superlu` or `pardiso`) is used, if it is set. The solver and the number of cores are printed at the beginning of the calculation. `--solver pardiso` stops with an error message if `pypardiso` is missing.

Both solvers give the same results up to round-off. If PARDISO has to modify pivots (e.g. for a model without sufficient supports) or if its solution is inaccurate, the system is solved again with SuperLU, so that singular systems are detected as before.

Time for one solution (stiffness matrices of cubes, 4 cores with 2.1 GHz):

| Elements | dofs | SuperLU | PARDISO, 1 core | PARDISO, 4 cores |
|---|---|---|---|---|
| `C3D10` | 9450 | 1.3 s | 0.24 s | 0.12 s |
| `C3D8` | 26460 | 6.8 s | 1.1 s | 0.42 s |
| `C3D10` | 26460 | 11.2 s | 1.3 s | 0.48 s |

Only the solution of the system of equations uses several cores, the assembly of the elements and of the contact does not. For large models `FORMULATION=VOIGT` (see below) reduces the time of the assembly.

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
| `*PLASTIC` | sigma, eps_p (one line per point): multilinear isotropic hardening, J2 plasticity (together with `*ELASTIC`), see [`docs/plasticity.md`](docs/plasticity.md) |
| `*CONDUCTIVITY`, `*EXPANSION`, `*DENSITY`, `*SPECIFIC HEAT` | one value each: thermomechanical model with the temperature as additional dof, see [`docs/thermomechanics.md`](docs/thermomechanics.md) |
| `*PLASTIC` with a third column (temperature), `*INELASTIC HEAT FRACTION` | thermoplasticity: temperature dependent hardening, Taylor-Quinney coefficient, see [`docs/thermoplasticity.md`](docs/thermoplasticity.md) |
| `*PHYSICAL CONSTANTS, ABSOLUTE ZERO=theta_Z` | activates the thermoelastic coupling (Gough-Joule effect) in the first law of thermodynamics |
| `*INITIAL CONDITIONS, TYPE=TEMPERATURE` | node/nset, temperature (default 0) |
| `*HERTZ` | delta_0, k [, n]: force law of a spring, only `T3D2` (not an Abaqus keyword, see below) |
| `*HERTZ, TYPE=GROOVE` | second data line: axis point (3), axis direction (3), lead: ball between two circular grooves, the contact angle follows the displacements |
| `*SOLID SECTION, ELSET=name, MATERIAL=name[, FORMULATION=TENSOR\|VOIGT]` | cross section area (only truss elements, not for `*HERTZ`). `FORMULATION` (not an Abaqus parameter, not for truss elements): element routine in tensor notation (default, for the development of material models) or the faster one in Voigt notation, same results |
| `*AMPLITUDE, NAME=name` | t1, a1, t2, a2, ... (load curve) |
| `*STEP [, INC=n] [, NAME=name] [, EXTRAPOLATION=NO\|LINEAR]` | (n: maximum number of increments, default max(100, period/dt); when it is reached, the step ends; `EXTRAPOLATION=LINEAR`: start vector of the Newton iteration extrapolated from the last increment, recommended for sliding contact, default `NO`) |
| `*STATIC [, DIRECT]` | initial time increment, time period [, minimum time increment [, maximum time increment]] |
| `*COUPLED TEMPERATURE-DISPLACEMENT [, STEADY STATE] [, DIRECT]` | as `*STATIC`, for thermomechanical models; the time is the physical time of the heat conduction |
| `*SOLVER CONTROLS` | maximum number of iterations, tolerance (not an Abaqus keyword; also for the following steps) |
| `*BOUNDARY [, AMPLITUDE=name] [, OP=MOD/NEW]` | node/nset, first dof [, last dof [, value]] or node/nset, ENCASTRE/PINNED |
| `*CLOAD [, AMPLITUDE=name] [, OP=MOD/NEW]` | node/nset, dof, value |
| `*CFLUX [, AMPLITUDE=name] [, OP=MOD/NEW]` | node/nset, 11, heat flow into the node (the temperature is dof 11, also in `*BOUNDARY`) |
| `*DLOAD [, AMPLITUDE=name]` | element/elset, BX/BY/BZ, value (body force per volume, acts only on these elements; several loads are summed up; only model data or first step) |
| `*END STEP` | |

Element types: `T1D2` (2-node truss in 1D, not an Abaqus type), `T3D2` (2-node truss in 3D), `CPE4` (4-node plane strain), `C3D8` (8-node hexahedron), `C3D4` and `C3D10` (tetrahedra with 4 and 10 nodes, see below). Element types of the same dimension can be combined in one model, i.e. `T3D2`, `C3D8`, `C3D4` and `C3D10` (see below). In each step the prescribed displacements and loads are scaled with one load curve: the amplitude referenced in the step, otherwise (models with one step) the only defined amplitude, otherwise a linear ramp over the step time (see *Several steps*). The keywords for contact, tie constraints and couplings are described below.

#### Automatic incrementation (cutback)
If the Newton iteration of an increment does not converge within the maximum number of iterations (`*SOLVER CONTROLS`), the increment is repeated from the last converged state with half the time increment (cutback); the displacements, the state variables and the friction history of the failed attempt are discarded. With contact, an error of the linear solver (singular system, e.g. a contact which is not closed yet) is treated in the same way; without contact it is an error of the model and the analysis stops. After two increments with fast convergence (at most half the maximum number of iterations) the time increment is increased by the factor 1.5 up to the maximum time increment. The analysis stops with an error, if the time increment gets smaller than the minimum time increment.

Defaults: minimum time increment `min(dt, 1e-5*period)` (as in Abaqus), maximum time increment = initial time increment (in Abaqus: the time period). Hence without convergence problems the increments are the same as with fixed time increments. The tolerance of `*SOLVER CONTROLS` is an absolute value of the residual: with large forces or penalties it can be below the round-off, then no increment converges and the tolerance has to be increased. `*STATIC, DIRECT`: fixed time increments, the analysis stops with an error without convergence. If the maximum number of increments `INC` is reached before the end of the time period, the step ends (warning after cutbacks: increase `INC`). `fem(..., return_all=True)` returns the reached time, the number of increments and of cutbacks.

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
| `truss_3d.inp` | 3D truss: tripod of `T3D2` elements with a force at the top (analytical solution in the file header) |
| `reinforced_block_3d.inp` | combined element types: block (`C3D8`) with four reinforcement bars (`T3D2`) under tension (analytical solution in the file header) |
| `ball_springs_3d.inp` | two blocks connected by two preloaded balls (contact angle 45 degrees), modelled as springs with a Hertz force law |
| `L_shape_plane_strain.inp` | 2D plane strain example of a L-shape with 3 elements |
| `beam_3d.inp` | 3D beam, clamped on one side, prescribed displacement at the other end |
| `beam_tet10_3d.inp` | as `beam_3d.inp`, but with 10-node tetrahedra (`C3D10`), comparison with beam theory, `C3D8` and `C3D4` in the file header |
| `plasticity_uniaxial_3d.inp` | bar with multilinear hardening: tension, unloading, reloading (analytical solution in the file header) |
| `plasticity_cylinder_2d.inp` | thick-walled cylinder under internal pressure, ideal plasticity, comparison with the solution of Hill |
| `thermo_bar_3d.inp` | clamped bar, one end is heated suddenly: transient heat conduction and thermal stress, then steady state (analytical solution in the file header) |
| `thermo_bimetal_3d.inp` | bimetal strip (steel/aluminium, `C3D10`), heated at the clamped end, comparison with the solution of Timoshenko |
| `thermoplastic_bar_3d.inp` | adiabatic tension with plastic dissipation and thermal softening (reference solution in the file header) |
| `necking_adiabatic_3d.inp` | localization in a tension bar due to adiabatic heating (run time about 2 minutes) |
| `necking_conduction_3d.inp` | same bar, slow loading with heat conduction: the deformation stays distributed (about 1 minute) |
| `friction_heat_2d.inp` | steel block sliding on a foundation: frictional heat in the contact surface, comparison with an analytical solution (run time about half a minute) |
| `friction_heat_3d.inp` | as `friction_heat_2d.inp` in 3D, surface-to-surface (mortar) contact (run time about 1 minute) |
| `contact_truss_1d.inp` | 1D truss pressed against a rigid wall (analytical solution in the file header) |
| `contact_block_2d.inp` | 2D block pushed by a moving rigid plane |
| `contact_indenter_2d.inp` | rigid half circle pressed into an elastic rectangular block |
| `contact_nts_2d.inp` | elastic block pressed onto an elastic foundation, node-to-segment contact with non-matching meshes |
| `contact_nts_3d.inp` | 3D: elastic block pressed onto an elastic foundation, node-to-surface contact with non-matching hexahedral meshes |
| `contact_tet10_3d.inp` | as `contact_nts_3d.inp`, but the foundation consists of quadratic tetrahedra (`C3D10`) |
| `contact_mortar_3d.inp` | as `contact_nts_3d.inp`, but surface-to-surface (mortar) contact |
| `tie_2d.inp` | line tie (2D): two non-matching meshes coupled by a tie constraint, patch test |
| `tie_3d.inp` | surface tie (3D): two non-matching hexahedral meshes coupled by a tie constraint, patch test |
| `tie_tet10_3d.inp` | surface tie (3D) between hexahedra (`C3D8`) and quadratic tetrahedra (`C3D10`), load by a distributing coupling, patch test |
| `two_ties_3d.inp` | two ties in one model: three stacked blocks (`C3D8`, `C3D10`, `C3D8`) with non-matching meshes, patch test |
| `coupling_2d.inp` | cantilever clamped by a kinematic coupling (RBE2) and loaded by a distributing coupling (RBE3) with force and moment |
| `coupling_3d.inp` | beam with a rigid end plate (RBE2, prescribed twist) and a load introduced by an offset bracket (RBE3) |
| `tie_contact_coupling_2d.inp` | three bodies: A and B tied (non-matching meshes), C pressed onto both by a distributing coupling (RBE3) with node-to-segment contact |
| `contact_cutback_2d.inp` | as `contact_nts_2d.inp`, but pushed sideways: increment 3 does not converge, cutback of the time increment and increase afterwards |
| `tie_contact_coupling_2pairs_2d.inp` | as `tie_contact_coupling_2d.inp`, but with two contact pairs (C on A, C on B): identical result |
| `contact_friction_2d.inp` | elastic block pressed onto an elastic foundation and pushed sideways: node-to-segment contact with Coulomb friction (stick and slip) |
| `contact_friction_3d.inp` | 3D: as `contact_friction_2d.inp`, node-to-surface contact with Coulomb friction, pushed in an oblique direction |
| `contact_mortar_tet10_3d.inp` | as `contact_mortar_3d.inp`, but the foundation consists of quadratic tetrahedra (`C3D10`) |
| `contact_mortar_tet10_block_3d.inp` | as `contact_mortar_tet10_3d.inp`, but the block consists of quadratic tetrahedra as well (run time about 1 minute) |
| `contact_mortar_friction_3d.inp` | as `contact_friction_3d.inp`, but surface-to-surface (mortar) contact with Coulomb friction (run time about 2 minutes) |
| `contact_press_slide_2d.inp` | as `contact_friction_2d.inp`, but in two steps: PRESS (all contact nodes stick), then SLIDE (all nodes slip, `|F_T| = mu F_N`) |
| `bolt_pretension_3d.inp` | M10 bolt with two plates (quarter model): pretension, then operating load with locked bolt, mortar contact, comparison with VDI 2230 (run time several minutes) |

Own boundary value problems can be defined in the same way.

### Plasticity
`*PLASTIC` after `*ELASTIC` activates J2 plasticity with multilinear isotropic hardening (small strains, consistent tangent, history variables at the Gauss points) for `CPE4`, `C3D8`, `C3D4` and `C3D10`, in tensor notation and with `FORMULATION=VOIGT`. `CPE4` and `C3D8` use the B-bar method, otherwise they lock for the isochoric plastic flow. The equivalent plastic strain is written to the .vtu file (`Eq_Plastic_Strain`). Equations, history variables and verification: [`docs/plasticity.md`](docs/plasticity.md).

### Thermomechanics
If the materials have `*CONDUCTIVITY`, the temperature is an additional dof of every node (`ndf=ndm+1`, input number 11 as in Abaqus). Displacements and temperature are solved together (monolithic, consistent nonsymmetric tangent): thermal expansion in Hooke's law and heat conduction from the first law of thermodynamics, transient or steady state. Available for `CPE4`, `C3D8`, `C3D4` and `C3D10`, in tensor notation and with `FORMULATION=VOIGT`. `Temperature` and `Heat_Flux` are written to the .vtu file. Equations, units, notes and verification: [`docs/thermomechanics.md`](docs/thermomechanics.md).

### Thermoplasticity
`*PLASTIC` together with `*CONDUCTIVITY`: the yield stress can depend on the temperature and the plastic dissipation, scaled with the Taylor-Quinney coefficient (`*INELASTIC HEAT FRACTION`), is a heat source in the first law of thermodynamics. Monolithic with consistent tangent, in tensor notation and with `FORMULATION=VOIGT`. Equations, verification, limits of the necking examples: [`docs/thermoplasticity.md`](docs/thermoplasticity.md).

### Frictional heat
The frictional work of the contact (all contact types, 2D and 3D, also rigid surfaces) heats the surfaces (`*GAP HEAT GENERATION`), `*GAP CONDUCTANCE` adds heat transfer between them. Where the plastic dissipation (elements) and the frictional work (contact) arise and how both are assembled into the first law of thermodynamics: [`docs/heat_sources.md`](docs/heat_sources.md).

### Tetrahedra
`C3D4` (linear, 1 Gauss point) and `C3D10` (quadratic, 4 Gauss points) use the same element routines as `C3D8`, also with `FORMULATION=VOIGT`. The node order is the one of Abaqus (`C3D10`: mid-side nodes 5=1-2, 6=2-3, 7=3-1, 8=1-4, 9=2-4, 10=3-4). Notes:

- `C3D4` has constant strain and is much too stiff in bending and for a Poisson's ratio close to 0.5. `C3D10` is recommended (see `beam_tet10_3d.inp`).
- `C3D10` with a body force: the corner nodes get -1/20 and the mid-side nodes 1/5 of the element load. This is correct.
- `C3D4` and `C3D8` can be connected by common nodes. `C3D10` does not fit to linear elements (`C3D8`, `C3D4`): with common nodes there are gaps between the nodes, a warning is printed. Use separate nodes and a tie (see `tie_tet10_3d.inp`).
- Element faces: `S1`=n1-n2-n3, `S2`=n1-n4-n2, `S3`=n2-n4-n3, `S4`=n3-n4-n1 (as in Abaqus, `C3D10` with the mid-side nodes). They can be used for ties, couplings, pre-tension sections and contact. In a distributing coupling the weights of `C3D10` faces are those of a constant pressure: corner nodes 0, mid-side nodes 1/3 of the face area.
- Contact: the faces can be used as slave and master surface of the node-to-surface contact (also with friction), every `C3D10` face is divided into 4 plane triangles for this purpose. With `C3D10` as slave the contact pressure is then not uniform, because every node has the same penalty. `TYPE=SURFACE TO SURFACE` (also with friction) is recommended: it passes the contact patch test for all combinations of `C3D8`, `C3D4` and `C3D10`.
- `tet_mesh()` in `src_FEM/main/structured_mesh.py` splits a structured mesh of hexahedra into tetrahedra.

### Combining element types
Truss elements (`T3D2`, `src_FEM/element/element_truss.py`) and hexahedrons (`C3D8`) can be used in one model, e.g. reinforcement bars or tension rods. They are connected by common nodes. Notes:

- Every truss needs a `*SOLID SECTION` with its cross section area. A section may contain both element types, the area is only used for the trusses. The volume of the bars is not subtracted from the surrounding hexahedrons.
- A truss only has axial stiffness. Displacements perpendicular to it have to be supported by other elements or boundary conditions; otherwise the calculation stops with an error message or (nearly singular system) gives a warning.
- The stress in the .vtu file is the tensor `sigma t x t` (`t`: direction of the truss) for the trusses, its trace is the axial stress.
- `*DLOAD` acts only on the given elements. For trusses it is a force per volume (cross section area times length); springs have no volume and carry no body force.

The difficulties and the next steps for further element types are described in `docs/mixed_element_types.md`.

### Springs with a Hertz force law (balls)
A `T3D2` element with the material law `*HERTZ` is a nonlinear spring (`src_FEM/element/element_spring.py`, `src_FEM/element/hertz_material.py`), e.g. the replacement of a ball in a ball screw:

```
*ELEMENT, TYPE=T3D2, ELSET=BALLS
101, 51, 52
*MATERIAL, NAME=BALL
*HERTZ
0.002, 1.0e6
*SOLID SECTION, ELSET=BALLS, MATERIAL=BALL
```

- Force law: `F = k (delta + delta_0)^n` for `delta + delta_0 > 0`, otherwise `F = 0` (no tension). `delta` is the approach of the two nodes and is calculated by the element. `delta_0 > 0` is a preload (oversize), `delta_0 < 0` a clearance; it acts completely from the first increment on. The exponent `n` is optional (default 1.5: Hertz, 1: linear). `k` has the unit force/length^n and contains both contacts of the ball.
- The two nodes define the direction (contact angle), which stays constant (small displacements and rotations). Four-point contact: two crossed springs per ball.
- The spring nodes should be connected to an area of the raceway by a distributing coupling (`*COUPLING`, `*DISTRIBUTING` with dofs 1-3); a force on a single node of the raceway gives a mesh dependent deformation.
- Open springs get a small stiffness in the tangent only, which does not change the converged solution. Models which are only held by springs need more iterations if springs open or close (`*SOLVER CONTROLS`, e.g. 30); with too few iterations the increment is divided (cutback).
- Output: compression, force and state (closed/open) of every spring in the terminal, `Axial_Force` in the .vtu file (tension positive, also for trusses). `Spring_Force` is the force vector on the second node of every spring (the first node gets the opposite force), e.g. for arrows in Paraview: `Cell Centers`, then `Glyph` (arrow, orientation and scale array `Spring_Force`).

#### Ball in circular grooves: contact angle follows the load
With `TYPE=GROOVE` (`src_FEM/element/element_spring_groove.py`) the two nodes are the **centres of curvature of the grooves** instead of the contact points:

```
*MATERIAL, NAME=BALL
*HERTZ, TYPE=GROOVE
0.0, 335000, 1.5
0, 0, 0,  0, 0, 1,  17
```

The second line describes the groove: a point on the axis, the direction of the axis and the lead (axial distance of one turn, right-handed positive, 0 for a ring groove as in a ball bearing).

| | `*HERTZ` | `*HERTZ, TYPE=GROOVE` |
|---|---|---|
| Nodes | contact points, distance = ball diameter `d` | centres of curvature, distance `A_0 = 2 r - d` (`r`: groove radius) |
| Vector between the nodes | `X_2 - X_1`, constant | `a = P (X_2+u_2-X_1-u_1)`, `P = I - s x s` |
| Direction | `t = (X_2-X_1)/L`, constant | `t = a/|a|`, depends on `u` |
| Compression | `delta = -t . (u_2-u_1)` | `delta = |a| - A_0` |
| Force on node 2 | `+F t` | `-F t` (the centres are pulled together, the ball is compressed) |
| Tangent | `F' t x t` | `F' t x t + F/|a| (P - t x t)` |

- `F(delta)` is identical in both models. `s` is the direction of the groove: there is no force in this direction, the ball rolls.
- Both grooves have the same direction of force, `k` contains both contacts. Mass, friction and spin of the ball are not included.
- The spring nodes are not on the raceway. The distributing coupling should use the nodes of the raceway around the contact point.
- Output as above. `Axial_Force` is negative for a compressed ball, `Spring_Force` contains the current direction.

### Penalty contact
Penalty contact, frictionless or with Coulomb friction (small strain setting, contact kinematics evaluated in the current configuration `x = X + u`) is implemented in `src_FEM/contact`. For every slave node the normal gap `g` and the outward normal `n` of the master surface are evaluated; for `g < 0` the contact force `-eps*g*n` is added to the residual and the consistent contact stiffness to the tangent matrix. The contact forces are written to the terminal and to the .vtu output (`F_contact`).

Input (several contact pairs are possible):

| Keyword | Data lines |
|---|---|
| `*SURFACE, NAME=name, TYPE=NODE` | nodes / node sets (slave surface) |
| `*SURFACE, NAME=name, TYPE=ELEMENT` | element / element set, face (master surface of a deformable body, or slave surface: its nodes are the slave nodes; CPE4: `S1`..`S4`, C3D8: `S1`..`S6`, see tie constraints) |
| `*RIGID SURFACE, NAME=name, TYPE=PLANE` | point x, y [, z] / outward normal nx, ny [, nz] (not an Abaqus keyword) |
| `*RIGID SURFACE, NAME=name, TYPE=CIRCLE` | center x, y [, z] / radius / optional: direction of the half circle (not an Abaqus keyword) |
| `*CONTACT PAIR, PENALTY=eps [, INTERACTION=name] [, TYPE=NODE TO SURFACE \| SURFACE TO SURFACE]` | slave surface, master surface (without `INTERACTION`: frictionless; `TYPE=SURFACE TO SURFACE`: mortar contact in 3D, default: node-to-surface) |
| `*SURFACE INTERACTION, NAME=name` | no data lines, followed by `*FRICTION` |
| `*FRICTION [, PENALTY=eps_T]` | friction coefficient mu (Coulomb); `PENALTY`: tangential penalty parameter (not an Abaqus parameter, default: penalty of the contact pair) |
| `*GAP HEAT GENERATION` | eta, beta (after `*SURFACE INTERACTION`, thermomechanical models): part of the frictional work converted to heat (default 1), part flowing into the slave surface (default 0.5) |
| `*GAP CONDUCTANCE` | h_c: heat flow per area and temperature difference of the closed contact, rigid surfaces: constant temperature with `*RIGID SURFACE, ..., TEMPERATURE=` |
| `*BOUNDARY` (in the step) | rigid surface, first dof [, last dof [, value]]: translation of the rigid surface |

Several contact pairs: one data line per pair (or several `*CONTACT PAIR` blocks, each with its own penalty). Every pair adds its contact forces and stiffness; the forces of each pair are written separately to the terminal (`F_contact` in the .vtu file is the sum of all pairs). With several pairs the rigid surfaces are written to `<name>rigid_<surface>_<step>.vtp`. A node may be slave in several pairs (e.g. a body lying on two other bodies, `examples/tie_contact_coupling_2pairs_2d.inp`). Not possible (error message): the same pair twice, an undefined slave surface, nodes which are slave and master of the same pair (self contact). Two-sided contact (each body is slave and master in one of two pairs) gives a warning: the contact is enforced twice and the node-to-segment contact can lock.

#### Contact with a rigid body
`src_FEM/contact/penalty_contact_rigid.py`: the rigid body is a plane (1D: point, 2D: line, 3D: plane) with gap `g = (x - X_R) . n`, or a circle (2D) / sphere (3D) with gap `g = |x - c| - R`, optionally restricted to a half circle. The rigid body is translated by the values of `*BOUNDARY`, scaled by the load curve. Its current position is written to `<name>rigid_<step>.vtp`, which can be loaded together with the .vtu files in Paraview.

#### Node-to-segment contact between deformable bodies (2D)
`src_FEM/contact/penalty_contact_nts.py`: slave nodes are projected onto linear master segments (element faces of the master surface); for `0 <= xi <= 1` and `g < 0` the contact force acts on the slave node and the two master nodes, together with the consistent tangent (including the terms from the rotation of the master segment). A global (brute force) search is used, which is sufficient for small examples.

#### Node-to-surface contact between deformable bodies (3D)
`src_FEM/contact/penalty_contact_nts3d.py` (theory: `docs/contact_3d_surface_to_surface.md`): the master surface consists of bilinear element faces (C3D8, `S1`..`S6`) or triangles (C3D4, and C3D10 with 4 triangles per face) (the node order is adjusted such that the normal points out of the master body). Every slave node is projected onto the master faces (closest point projection, local Newton iteration); the face with a projection inside and the smallest `|g|` is taken. For `g < 0` the contact force `-eps*g*N` acts on the slave node and the four (triangle: three) master nodes, together with the consistent tangent (15x15 or 12x12, including the rotation of the master normal, the movement of the projection point and the warping of the face). Slave nodes on the boundary of the master surface keep the contact within a small extension of the master faces (2% in the face coordinates). On triangles a slave node stays on the triangle of the last Newton iteration within the same 2%; otherwise it could jump between two neighbouring triangles in every iteration. Coulomb friction is possible (see below). As in 2D, the node-to-surface contact does not pass the contact patch test for non-matching meshes; the penalty `eps` is a nodal penalty (force/length).

With load control the slave body has to be supported in the first iteration: a gap of exactly zero is not in contact, use a small initial overlap or a prescribed displacement. If nodes switch between open and closed and the iteration does not converge, use a smaller penalty, smaller load increments or more iterations.

#### Surface-to-surface (mortar) contact between deformable bodies (3D)
`src_FEM/contact/penalty_contact_mortar3d.py` (`*CONTACT PAIR, TYPE=SURFACE TO SURFACE`, theory: `docs/contact_3d_surface_to_surface.md`, section 6): slave and master surface are element surfaces (faces of C3D8, C3D4 and C3D10 in any combination). The contact condition is enforced in a weak (integral) sense: with the mortar integrals `D_jk = int N_j N_k dA`, `M_jl = int N_j N^m_l dA` over the overlap of slave and master faces (projection into the plane of the slave face, polygon clipping, triangulation, 7-point rule) (C3D10: the weight `N_j` is linear on 4 triangles of the face, `N_k` and `N^m_l` are the quadratic shape functions) every slave node `j` gets a weighted gap `g_j = n_j . (sum_l M_jl x_l - sum_k D_jk x_k)` (`n_j`: averaged slave normal) and the nodal area `A_j = sum_k D_jk`. The contact pressure is `p_j = eps <-g_j>/A_j`, i.e. `eps` is a pressure per length of mean penetration (unlike the nodal penalty of the node-to-surface contact). The forces `-p_j D_jk n_j` (slave) and `p_j M_jl n_j` (master) are in equilibrium, and a constant pressure is transferred exactly across non-matching meshes (contact patch test, `tests/test_contact_mortar3d.py`). The tangent is consistent, including the derivatives of the overlap polygons and projections, which are computed by complex step differentiation for every pair of faces. Coulomb friction is possible (see below). The output lists the mean gap `g_j/A_j` and the pressure `p_j` of the slave nodes (with friction: the tangential traction `|t_T|`).

#### Coulomb friction
`src_FEM/contact/friction.py`, for the rigid plane/circle (2D, 3D), the node-to-segment contact (2D), the node-to-surface contact (3D, `src_FEM/contact/penalty_contact_nts3d.py`) and the surface-to-surface contact (3D, `src_FEM/contact/penalty_contact_mortar3d.py`). Penalty regularized Coulomb law, analogous to elasto-plasticity: every slave node in contact has an anchor (stick) point on the master surface (NTS: convective coordinate(s) on the master segment/face, rigid body: point fixed to the rigid body). In 3D the tangential gap is a vector in the tangent plane of the master face, `g_T = (I - n x n)(x_s - x_m(xi_0))`; its second derivatives in the tangent are computed by complex step differentiation. Surface-to-surface (mortar): every slave node `j` has the objective weighted slip increment `u_j = sum_l (M_jl - M^n_jl) x_l - sum_k (D_jk - D^n_jk) x_k` (`D^n`, `M^n`: rows of the last converged increment, evaluated with the current positions) and the trial traction `t_tr = (I - n_j x n_j)(t^n_j + eps_T u_j/A_j)` (`t^n_j`: traction of the last converged increment, history variable); the traction `p_j n_j + t_j` is distributed with `D` and `M`. Here `eps_T` is a pressure per length of slip, like `eps`. With the tangential gap `g_T` to the anchor point the trial force is `t_tr = eps_T g_T`; for `|t_tr| <= mu p` (`p = -eps g_N`) the node sticks, otherwise it slips with `t = mu p t_tr/|t_tr|` (return mapping) and the anchor point is moved. The anchor points are history variables: they are updated only after convergence of an increment (friction is path dependent, the result depends on the load increments).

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
| `*SURFACE, NAME=name, TYPE=ELEMENT` | element / element set, face (master and slave surface; CPE4: `S1`..`S4`, C3D8: `S1`=n1-n2-n3-n4, `S2`=n5-n8-n7-n6, `S3`=n1-n5-n6-n2, `S4`=n2-n6-n7-n3, `S5`=n3-n7-n8-n4, `S6`=n4-n8-n5-n1, C3D4 and C3D10: `S1`..`S4`, see *Tetrahedra*) |
| `*SURFACE, NAME=name, TYPE=NODE` | nodes / node sets (slave surface, always node-to-surface) |
| `*TIE, NAME=name [, TYPE=SURFACE TO SURFACE \| NODE TO SURFACE] [, ADJUST=YES \| NO] [, POSITION TOLERANCE=x]` | slave surface, master surface |

In 2D the master is a line (element edges), in 3D a surface (element faces). As in Abaqus, `ADJUST=YES` (default) moves the slave nodes onto the master surface, slave nodes farther away than the position tolerance (default: 5% of the typical master facet size) are not tied, and the coarser mesh should be chosen as master. Slave dofs with a Dirichlet condition are removed from the tie (overconstraint), chained ties are resolved. The constraint forces are written to the terminal and to the .vtu output (`F_constraint`). A line tie in 3D (e.g. along an edge) is available via the Python interface (`type='line'`).

Hexahedra and tetrahedra: the faces of `C3D8` (4 nodes), `C3D4` (3 nodes) and `C3D10` (6 nodes) can be combined, on both sides and also within one surface. Faces of `C3D10` have to be plane with straight edges (otherwise error message). If slave and master surface overlap only in a very narrow strip at the edge of the master, the coupling coefficients can be wrong; then a warning is printed. A model can have any number of ties: one `*TIE` block per tie, or several data lines in one block (same name and parameters), see `two_ties_3d.inp`. Two ties may have common slave nodes (e.g. at a common edge): they are tied by the first tie (warning), the second one takes their displacement into account. The patch test is passed in this case as well.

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

### Bolt pretension
`src_FEM/main/pretension.py` (theory and example: `docs/bolt_pretension.md`): the bolt is cut at an internal element surface, the nodes are duplicated automatically and coupled by one additional unknown `delta` (adjustment), `u_A = u_B + delta n`. During tightening the force `F_V` acts on `delta`; afterwards `delta` is locked and the bolt force results from the operating load.

| Keyword | Data lines |
|---|---|
| `*PRE-TENSION SECTION, NAME=name, SURFACE=surface, NODE=node\|nset` | (element surface which cuts the bolt completely; node which is not part of the mesh, `delta` is its dof 1) |
| `*BOLT LOAD, TIGHTENING TIME=t` | name of the section, pretension force `F_V` (in the step, not an Abaqus keyword): linear ramp until `t` (time of this step), then locked, also in the following steps; independent of the load curve |

With several steps the bolts can be tightened in one step and the operating load applied in the next one, or the bolts are tightened one after the other. Bolts of a later step carry no axial force before. After a cutback an increment always ends at the tightening time, so that the full force is reached before locking. Bolt force and adjustment are written to the terminal for every increment. The example is generated by `docs/generate_bolt_pretension_3d.py`.

### Tests
`python -m pytest tests` (tie constraints, couplings, bolt pretension, error messages, input format, all examples and a three-body test combining tie, contact and distributing coupling, several contact pairs, friction, 3D node-to-surface and surface-to-surface contact with friction, automatic incrementation, several steps incl. press-then-slide).

### Benchmark
`python benchmarks/bench_2d.py [n1 n2 ...]` measures the time of assembly and solution for growing 2D models (`2n x n` elements) in tensor and in Voigt notation and compares the results. `--dense` adds the dense stiffness matrix, `--element` measures one single element (`CPE4`, `C3D8`), `--profile n` shows the most expensive functions.
