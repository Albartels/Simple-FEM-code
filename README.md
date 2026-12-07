# Simple-FEM-code

### A simple Finite Element Code for testing material routines and material models
The purpose of this Finite Element program is a have a simple Python-based enviroment for testing and demonstrating material models. The code is written in a generalized form such that even coupled problems like thermo-mechanics or magneto-mechanics can be included. However, also non-linearities in material evaluation laws can be included. This code is therefore not restricted to pure static problems. It can be extended also to dynamics or other field problems. In this version the FEM program accounts on simple Hookian material behavior in small strain theory.

### Restrictions of the Finite Element Code
Although its generalized program setup, the material behavior is restricted to small strain theory and Hookian material behavior. Contact mechanics is included in a simple form: frictionless penalty contact with a rigid body or between two deformable bodies in 2D (see below). 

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
| `*STEP [, INC=n]` | (n: maximum number of increments) |
| `*STATIC` | time increment, total time |
| `*SOLVER CONTROLS` | maximum number of iterations, tolerance (not an Abaqus keyword) |
| `*BOUNDARY [, AMPLITUDE=name]` | node/nset, first dof [, last dof [, value]] or node/nset, ENCASTRE/PINNED |
| `*CLOAD [, AMPLITUDE=name]` | node/nset, dof, value |
| `*DLOAD [, AMPLITUDE=name]` | elset, BX/BY/BZ, value (body force) |
| `*END STEP` | |

Element types: `T1D2` (2-node truss in 1D, not an Abaqus type), `CPE4` (4-node plane strain), `C3D8` (8-node hexahedron). Only one element type and one step per model are supported. All prescribed displacements and loads are scaled with one load curve: the amplitude referenced in the step, otherwise the only defined amplitude, otherwise a linear ramp over the step time. The keywords for contact are described below.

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

Own boundary value problems can be defined in the same way.

### Penalty contact
Frictionless penalty contact (small strain setting, contact kinematics evaluated in the current configuration `x = X + u`) is implemented in `src_FEM/contact`. For every slave node the normal gap `g` and the outward normal `n` of the master surface are evaluated; for `g < 0` the contact force `-eps*g*n` is added to the residual and the consistent contact stiffness to the tangent matrix. The contact forces are written to the terminal and to the .vtu output (`F_contact`).

Input (one contact pair per model):

| Keyword | Data lines |
|---|---|
| `*SURFACE, NAME=name, TYPE=NODE` | nodes / node sets (slave surface) |
| `*SURFACE, NAME=name, TYPE=ELEMENT` | element / element set, face `S1`..`S4` (master surface of a deformable body, CPE4: `S1`=n1-n2, `S2`=n2-n3, `S3`=n3-n4, `S4`=n4-n1) |
| `*RIGID SURFACE, NAME=name, TYPE=PLANE` | point x, y [, z] / outward normal nx, ny [, nz] (not an Abaqus keyword) |
| `*RIGID SURFACE, NAME=name, TYPE=CIRCLE` | center x, y [, z] / radius / optional: direction of the half circle (not an Abaqus keyword) |
| `*CONTACT PAIR, PENALTY=eps` | slave surface, master surface |
| `*BOUNDARY` (in the step) | rigid surface, first dof [, last dof [, value]]: translation of the rigid surface |

#### Contact with a rigid body
`src_FEM/contact/penalty_contact_rigid.py`: the rigid body is a plane (1D: point, 2D: line, 3D: plane) with gap `g = (x - X_R) . n`, or a circle (2D) / sphere (3D) with gap `g = |x - c| - R`, optionally restricted to a half circle. The rigid body is translated by the values of `*BOUNDARY`, scaled by the load curve. Its current position is written to `<name>rigid_<step>.vtp`, which can be loaded together with the .vtu files in Paraview.

#### Node-to-segment contact between deformable bodies (2D)
`src_FEM/contact/penalty_contact_nts.py`: slave nodes are projected onto linear master segments (element faces of the master surface); for `0 <= xi <= 1` and `g < 0` the contact force acts on the slave node and the two master nodes, together with the consistent tangent (including the terms from the rotation of the master segment). A global (brute force) search is used, which is sufficient for small examples.
