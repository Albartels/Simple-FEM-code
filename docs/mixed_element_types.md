# Different element types in one model

Analysis of the difficulties and implementation plan for Simple-FEM-code.
Status: `T3D2` is implemented and can be combined with `C3D8`. For this purpose A1-A6, C1, E1, E2 and the type `T3D2` of step 3 are done.
In addition, the force law `*HERTZ` is available for `T3D2` (nonlinear spring, e.g. as replacement of balls, see README).
B2 is done as well, and `shape_function` is now also used by the 3D contact and the ties.
B1 and B3 are done: `gaussintegrationdata(ndm,nen,nqp)` selects the rule by the element shape. `C3D4` (step 4) and
in addition `C3D10` are implemented and can be combined with `C3D8` (`C3D10` only with a warning: not conforming).
Step 5 (D1-D3: orientation, couplings, ties) is done for faces with 3 and 6 nodes, as well as pre-tension sections.
Of step 6 the node-to-surface contact (D4) is done; in the mortar contact (D5) these faces are rejected with a clear message.
Open are the steps 2, 4 (only `C3D6`), 6 (only D5).
Sections 1 and 2 describe the state before the change.

## 1. Summary

- The three existing types cannot be combined in a meaningful way: `T1D2` is 1D, `CPE4` 2D, `C3D8` 3D.
  Hence **two** things are needed: a generalized data structure and **new element types** of the same spatial dimension.
- The core problem: `nen`, `nqp`, `nst` are global quantities of the model, but have to become properties of the single element.
- The element routine `element_linear_elastic` already gets `nen` and `nqp` as arguments and can remain unchanged.
  A prototype (not in the repository) with `CPE3` + `CPE4` passes the patch test up to machine precision
  (displacement error 4e-20, scatter of the stress 4e-16 for |sigma| = 1).
- In 2D all element edges are lines with 2 nodes: tie, coupling and contact only need the edge table of the new elements there.
  In 3D triangular faces occur; this is where the largest effort is.

## 2. Difficulties

"Verified" means: the behaviour was confirmed by running the code.

### 2.1 Data structure and assembly

| No. | Location | Problem | Solution |
|---|---|---|---|
| A1 | `read_inp.py`, `read_inp()` | More than one type is rejected with an error message (verified). `ndm`, `nen`, `nqp`, `nst` come from this one type. | Pass on the type per element. Only require the same `ndm`. |
| A2 | `read_inp.py`, `connectivity` | Rectangular numpy array; `ValueError` for different numbers of nodes (verified). | List of lists |
| A3 | `get_input.py`, `input_data()` | `cn`, `edof`, `Xe`, `statVar` are created with the global `nen`/`nst`. | Set and use `elements[e].nen/nqp/nst/etype` |
| A4 | `read_inp.py`, `material` | `Element_type` belongs to the material (per section), and the parameters depend on the type (`[E, A]` or `[E, nu]`). A section with a mixed element set cannot be represented. | `Element_type` at the element; one material entry per (section, routine) |
| A5 | `assembly.py` | `gdof`, `ue` and the call of the element routine use the global `nen`, `nqp`, `nst`. An unknown type only prints a message and then assembles the values of the previous element. | Values from `elements[e]`; unknown type: stop |
| A6 | `FEM.py`, `tests/test_tie.py` | Fixed signatures and positions: `read_inp` returns 24 values, tests access them by index (`[21]`, `[22]`). | Keep the positions or change callers and tests together |

### 2.2 Shape functions and integration

| No. | Location | Problem | Solution |
|---|---|---|---|
| B1 | `gaussintegrationdata(ndm,nqp)` | Dimension and number of points do not define the rule uniquely. A triangle with 1 point would get the rule of the quadrilateral with weight 4 instead of 0.5 (verified). **Silent error by a factor of 8**, no message. | Selection by the element shape (`line`, `tri`, `quad`, `tet`, `wedge`, `hex`) |
| B2 | `shape_function`, index `a+nqp*q` | The index is only unique if `nqp>=nen` or `nqp=1`. For `C3D6` (6 nodes, 2 points) values overwrite each other (4 collisions), likewise for 6 nodes/3 points and 10/4. For `nqp>nen>1`, e.g. 4/9, the index exceeds the array (index calculated). | Arrays `shp[q,a]`, `dshp[q,a,i]`, adapt the element routines |
| B3 | `ansatz_function.py` | `sys.exit` with two arguments: `TypeError` instead of the error message (verified). | Join the text |

### 2.3 Loads

| No. | Location | Problem | Solution |
|---|---|---|---|
| C1 | `*DLOAD` | The element set is read, but ignored: the body force acts on **all** elements (verified). **Already the case before the change**, but more important with several parts and types. | `b_vec` per element |

### 2.4 Faces: tie, coupling, contact

In 2D (`CPE3`, `CPE4`) an entry in `ELEMENT_FACES` is sufficient. In 3D `C3D4` and `C3D6` produce triangular faces:

| No. | Location | Problem | Solution |
|---|---|---|---|
| D1 | `oriented_faces` | Only faces with 4 nodes are oriented outwards. | Normal also for 3 nodes |
| D2 | `coupling_constraint.tributary_areas` | `IndexError` for 3 nodes (verified) | Add the triangular face |
| D3 | `tie_constraint` | Master/slave as rectangular array; only 4 nodes allowed, mixed faces give a `ValueError` (both verified). `mortar_quad` with fixed 4x4 matrices. | Lists; shape functions and projection per face according to its number of nodes; `D` and `M` of variable size |
| D4 | `penalty_contact_nts3d` | Only 4 nodes (verified); fixed 15x15 tangent | Master with 3 nodes (12x12), check of the boundary in triangular coordinates |
| D5 | `penalty_contact_mortar3d` | Only 4 nodes (verified); vectorized arrays `(B,4,3)`, derivatives by complex step, friction history | Group the pairs by face type (tri/quad); most expensive item |

The contact with rigid bodies only works with slave nodes and is not affected.

### 2.5 Output

| No. | Location | Problem | Solution |
|---|---|---|---|
| E1 | `create_unstructuredgrid_vtk` | One cell type for the whole mesh (`SetCells`) | `InsertNextCell` per element with its own cell type (verified with triangle/quadrilateral) |
| E2 | `output_vtk` | The position of stress and volume in `statVar` follows from `ndm`. A truss in 2D/3D has `nst=2`, but `statVar[9]` would be read. | Uniformly 9 stress components + volume for all elements in 2D/3D |

### 2.6 Mechanics

- **Conforming transitions.** Common nodes are only sufficient if the interpolation on the face is the same as well.
  Linear elements in 2D (triangle, quadrilateral, truss) are always conforming. In 3D a `C3D8` face is bilinear, two `C3D4` faces are
  piecewise linear: the displacement has a gap along the diagonal, but the patch test with a linear field is still passed.
  `C3D6` connects conformingly with its quadrilateral faces. Alternative: tie between separate meshes.
- **Stiffening.** `CPE3` and `C3D4` have constant strain: too stiff in bending, locking for nu close to 0.5.
- **Trusses in 2D/3D.** `element_linear_elastic_1d` stops for `ndm>1`. A new routine with a direction vector is necessary.
  A truss has no lateral stiffness: nodes whose trusses all lie on one line or in one plane make the system singular.
  Round-off often hides this (verified); `solve.py` therefore estimates the condition number and prints a warning.
  In 2D (plane strain, thickness 1) the area of the truss is an area per unit thickness.
- **Degrees of freedom.** All continuum and truss elements have `ndf=ndm`; the global value can remain.
  Beams and shells need rotations at the nodes (`dof=(node-1)*ndf+d` is used in many places) and would be a project of their own.

## 3. Implementation steps

After every step all existing tests have to pass unchanged.

| Step | Content | Items | Verification |
|---|---|---|---|
| 1 | Restructuring without new function: `nen`, `nqp`, `nst`, `Element_type` per element; integration according to the element shape; index `[q,a]`; `*DLOAD` per element set; output per cell | A1-A6, B1-B3, C1, E1, E2 | existing tests and examples with identical results; new test of `*DLOAD` on a part of the model |
| 2 | `CPE3`, combination with `CPE4` | edge table | mixed patch test; tie, coupling and contact at triangle edges |
| 3 | Trusses `T2D2`, `T3D2`, combination with the continuum | 2.6 | truss in arbitrary direction analytically; block with reinforcing bars |
| 4 | `C3D4`, `C3D6`, combination with `C3D8` (volume) | shape functions, integration, face table | mixed patch tests |
| 5 | Triangular faces: orientation, coupling, tie | D1-D3 | patch test tie tri/quad |
| 6 | Triangular faces in contact: first node-to-surface, then mortar | D4, D5 | tangent against difference quotient; contact patch test (mortar) |

Step 1 is the prerequisite of everything else. Steps 2, 3 and 4 are independent of each other afterwards;
5 and 6 are based on 4. Until 5 and 6 are finished, triangular faces in 3D shall be rejected with a clear message.

## 4. Open decisions

1. Which element types are needed? (Proposal: first `CPE3` + `CPE4`)
2. Is contact on triangular faces in 3D needed? (Step 6, largest effort)
3. `*DLOAD` only on the given element set: decided and implemented.
