# Simple-FEM-code

### A simple Finite Element Code for testing material routines and material models
The purpose of this Finite Element program is a have a simple Python-based enviroment for testing and demonstrating material models. The code is written in a generalized form such that even coupled problems like thermo-mechanics or magneto-mechanics can be included. However, also non-linearities in material evaluation laws can be included. This code is therefore not restricted to pure static problems. It can be extended also to dynamics or other field problems. In this version the FEM program accounts on simple Hookian material behavior in small strain theory.

### Restrictions of the Finite Element Code
Although its generalized program setup, the material behavior is restricted to small strain theory and Hookian material behavior. Contact mechanics is not included in this code. 

### Running the code
The following Finite Element code is written in Python. For execution of the program the standard module numpy and the visualization toolkit vtk are required. The boundary value problem is read from an input file:

```
python FEM.py examples/truss_1d.inp
python FEM.py examples/L_shape_plane_strain.inp
python FEM.py examples/beam_3d.inp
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

Element types: `T1D2` (2-node truss in 1D, not an Abaqus type), `CPE4` (4-node plane strain), `C3D8` (8-node hexahedron). Only one element type and one step per model are supported. All prescribed displacements and loads are scaled with one load curve: the amplitude referenced in the step, otherwise the only defined amplitude, otherwise a linear ramp over the step time. Keywords for penalty contact (`*SURFACE`, `*RIGID SURFACE`, `*CONTACT PAIR`) are already read (see `read_inp.py`), the contact formulation itself is not part of this version.

### Examples
In the folder `examples` three boundary value problems are provided: a 1D truss (`truss_1d.inp`), a 2D plane strain example of a L-shape with 3 elements (`L_shape_plane_strain.inp`) and a 3D beam, which is clamped on one side (`beam_3d.inp`). Own boundary value problems can be defined in the same way.
