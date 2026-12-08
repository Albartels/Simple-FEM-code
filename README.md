# Simple-FEM-code

### A simple Finite Element Code for testing material routines and material models
The purpose of this Finite Element program is a have a simple Python-based enviroment for testing and demonstrating material models. The code is written in a generalized form such that even coupled problems like thermo-mechanics or magneto-mechanics can be included. However, also non-linearities in material evaluation laws can be included. This code is therefore not restricted to pure static problems. It can be extended also to dynamics or other field problems. In this version the FEM program accounts on simple Hookian material behavior in small strain theory.

### Restrictions of the Finite Element Code
Although its generalized program setup, the material behavior is restricted to small strain theory and Hookian material behavior. Contact mechanics is not included in this code. 

### Running the code
The following Finite Element code is written in Python. For execution of the program the standard module numpy and the visualization toolkit vtk are required. Under Pyton 3.6 the code was developed and can be started easily in Anaconda-Spyder. Simply copy the files and start to run the file FEM.py. The output is a vtk format, which can be read with the visualization program Paraview.

### Examples: 
In the main file FEM.py three boundary value problems can be tested. A 1D truss, a 2D plane strain example of a L-shape (3 elements) and a 3D beam, which is clamped on one side. Of course, it is possible to generate own boundary value problems. Only the input convention (see examples) should be guaranteed, such that the code runs successfully. 

### Tie constraints (master-slave coupling of nodes)
Independently meshed parts can be coupled with tie constraints, comparable to `*TIE` in Abaqus (`src_FEM/main/tie_constraint.py`). The slave dofs are expressed by the master dofs, u_s = C u_m, and eliminated from the system of equations with the transformation u = T u_I, i.e. (T^T K T) du_I = T^T r.
* `type`: `'line'` (2-noded master segments, 2d or 3d) or `'surface'` (4-noded master faces, 3d)
* `formulation`: `'node_to_surface'` (slave nodes are projected onto the master, C are the master shape functions at the projection point) or `'surface_to_surface'` (mortar method, C = D^-1 M, passes the patch test also for non-matching meshes)
* optional: `position_tolerance`, `adjust` (move slave nodes onto the master), `dofs` (tied dofs)

Slave dofs with a Dirichlet condition are removed from the tie (overconstraint), chained ties are resolved. The tie forces are written to the output (`F_tie`). Examples: `examples/input_tie_2d.py` (line tie, plane strain) and `examples/input_tie_3d.py` (surface tie), selectable in FEM.py. Tests: `python -m pytest tests`.
