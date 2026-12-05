# Simple-FEM-code

### A simple Finite Element Code for testing material routines and material models
The purpose of this Finite Element program is a have a simple Python-based enviroment for testing and demonstrating material models. The code is written in a generalized form such that even coupled problems like thermo-mechanics or magneto-mechanics can be included. However, also non-linearities in material evaluation laws can be included. This code is therefore not restricted to pure static problems. It can be extended also to dynamics or other field problems. In this version the FEM program accounts on simple Hookian material behavior in small strain theory.

### Restrictions of the Finite Element Code
Although its generalized program setup, the material behavior is restricted to small strain theory and Hookian material behavior. Contact mechanics is included in a first, simple version (see below). 

### Running the code
The following Finite Element code is written in Python. For execution of the program the standard module numpy and the visualization toolkit vtk are required. Under Pyton 3.6 the code was developed and can be started easily in Anaconda-Spyder. Simply copy the files and start to run the file FEM.py. The output is a vtk format, which can be read with the visualization program Paraview.

### Examples: 
In the main file FEM.py three boundary value problems can be tested. A 1D truss, a 2D plane strain example of a L-shape (3 elements) and a 3D beam, which is clamped on one side. Of course, it is possible to generate own boundary value problems. Only the input convention (see examples) should be guaranteed, such that the code runs successfully. 


### Penalty contact
#### Contact with a rigid body
Frictionless node-to-rigid-surface contact is implemented with the penalty method in `src_FEM/contact/penalty_contact_rigid.py`. For every slave node the normal gap `g` and the outward normal `n` of the rigid body are evaluated; for `g < 0` the contact force `-eps*g*n` is added to the residual and the consistent contact stiffness to the tangent matrix. The rigid body is translated by `u_R`, which is scaled by the load curve. Available rigid bodies:
* `'plane'` (1d: point, 2d: line, 3d: plane): point `X_R` and outward normal `n`, gap `g = (x - X_R) . n`
* `'circle'` (2d: circle, 3d: sphere): center `c` and radius `R`, gap `g = |x - c| - R`; optionally only a half circle is used as contact surface

Contact is activated by returning an additional `contactparameter` from the input function (default: `contactparameter=None`, i.e. no contact):
* `[penalty,slave_nodes,'plane',X_R,normal,u_R]`
* `[penalty,slave_nodes,'circle',center,radius,u_R,half]`
* `[penalty,slave_nodes,'nts',master_segments]` (node-to-segment, see below)

Examples provided in `FEM.py`:
* `input_contact_truss()`: 1D truss pressed against a rigid wall (analytical solution in the file header)
* `input_contact_block_2d()`: 2D plane strain block pushed by a moving rigid plane
* `input_contact_indenter_2d()`: rigid half circle pressed into an elastic rectangular block (2D plane strain)
* `input_contact_nts_2d()`: elastic block pressed onto an elastic foundation, node-to-segment contact with non-matching meshes (2D plane strain)

The contact forces are written to the terminal and to the .vtu output (`F_contact`). The rigid body is written in its current position to `<name>rigid_<step>.vtp`, which can be loaded together with the .vtu files in Paraview.

#### Node-to-segment contact between deformable bodies (2D)
`src_FEM/contact/penalty_contact_nts.py` contains a frictionless node-to-segment penalty contact between two deformable bodies in 2D. Slave nodes are projected onto linear master segments (`xi`, gap `g` and normal evaluated in the current configuration `x = X + u`); for `0 <= xi <= 1` and `g < 0` the contact force `-eps*g*N` acts on the slave node and the two master nodes, together with the consistent tangent (including the terms from the rotation of the master segment). The master segments are given as node pairs `[n1,n2]`, ordered counter clockwise around the master body, such that the outward normal lies on the right hand side of `n1 -> n2`. A global (brute force) search is used, which is sufficient for small examples.
