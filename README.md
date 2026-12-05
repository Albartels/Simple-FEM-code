# Simple-FEM-code

### A simple Finite Element Code for testing material routines and material models
The purpose of this Finite Element program is a have a simple Python-based enviroment for testing and demonstrating material models. The code is written in a generalized form such that even coupled problems like thermo-mechanics or magneto-mechanics can be included. However, also non-linearities in material evaluation laws can be included. This code is therefore not restricted to pure static problems. It can be extended also to dynamics or other field problems. In this version the FEM program accounts on simple Hookian material behavior in small strain theory.

### Restrictions of the Finite Element Code
Although its generalized program setup, the material behavior is restricted to small strain theory and Hookian material behavior. Contact mechanics is included in a first, simple version (see below). 

### Running the code
The following Finite Element code is written in Python. For execution of the program the standard module numpy and the visualization toolkit vtk are required. Under Pyton 3.6 the code was developed and can be started easily in Anaconda-Spyder. Simply copy the files and start to run the file FEM.py. The output is a vtk format, which can be read with the visualization program Paraview.

### Examples: 
In the main file FEM.py three boundary value problems can be tested. A 1D truss, a 2D plane strain example of a L-shape (3 elements) and a 3D beam, which is clamped on one side. Of course, it is possible to generate own boundary value problems. Only the input convention (see examples) should be guaranteed, such that the code runs successfully. 


### Penalty contact with a rigid body (first step)
Frictionless node-to-rigid-surface contact is implemented with the penalty method in `src_FEM/contact/penalty_contact_rigid.py`. The rigid body is described by a rigid plane (1d: point, 2d: line, 3d: plane) given by a point `X_R`, its outward normal `n` (pointing towards the deformable body) and a translation `u_R`, which is scaled by the load curve. For every slave node the normal gap `g = (X + u - X_R - u_R) . n` is evaluated; for `g < 0` the contact force `-eps*g*n` is added to the residual and the contact stiffness `eps * n x n` to the tangent matrix.

Contact is activated by returning an additional `contactparameter=[penalty,slave_nodes,X_R,normal,u_R]` from the input function (default: `contactparameter=None`, i.e. no contact). Two examples are provided in `FEM.py`:
* `input_contact_truss()`: 1D truss pressed against a rigid wall (analytical solution in the file header)
* `input_contact_block_2d()`: 2D plane strain block pushed by a moving rigid plane

The contact forces are written to the terminal and to the .vtu output (`F_contact`).
