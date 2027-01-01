# Bolt pretension with a pre-tension section

Implementation: `src_FEM/main/pretension.py`, input: `src_FEM/main/read_inp.py`, example: `examples/bolt_pretension_3d.inp`, tests: `tests/test_pretension.py`.

## 1. Formulation

The bolt shank is cut at an internal plane surface. The nodes of the section are duplicated: side A belongs to the elements whose faces define the surface, side B to the elements behind it (`n`: unit normal from A to B; which of the two sides is used does not matter). All node pairs are coupled by one unknown, the adjustment `delta`:

    u_A = u_B + delta n

`delta > 0` means that the two halves overlap, i.e. the bolt is shortened, as it is by turning the nut. The condition is a linear constraint `u = T u_I` like the ties and couplings and is eliminated in the same way, `(T^T K T) du_I = T^T r`. No Lagrange multipliers are necessary and the structure of the system is unchanged. The equation of `delta` is

    n . sum_A f_int,A + F_V = 0

so the force conjugate to `delta` is the axial force of the bolt.

| Stage | `delta` | bolt force |
|---|---|---|
| 1. tightening, `t <= TIGHTENING TIME` | free | prescribed, linear ramp from 0 to `F_V` |
| 2. operation, `t > TIGHTENING TIME` | locked at its value | result: reaction at `delta` |

Assumptions: small strains (the direction `n` is constant), plane section, no torsion from tightening, no thread and no embedding (loss of preload).

The original section nodes stay on side B. Boundary conditions at section nodes (e.g. symmetry) therefore act on independent dofs and are transferred to side A by the constraint.

## 2. Input

    *PRE-TENSION SECTION, NAME=BOLT1, SURFACE=BOLT_CUT, NODE=936
    ...
    *BOLT LOAD, TIGHTENING TIME=1.0
    BOLT1, 7000.

* `SURFACE`: element surface with the faces on one side of the cut. It has to be plane and has to cut the bolt completely (both is checked). Possible for `CPE4`, `C3D8`, `C3D4` and `C3D10`; the elements on both sides need the same faces (not `C3D8` on one side and tetrahedra on the other).
* `NODE`: a node which is not part of the mesh. Its dof 1 is `delta`, dofs 2 and 3 are fixed automatically.
* The preload is independent of the load curve. With one step the amplitude of the operating load has to be zero until the tightening time, e.g. `0., 0., 1., 0., 2., 1.` Without amplitude: tightening with `*BOLT LOAD` in the first step and `*CLOAD` in the second step.
* The tightening time has to be a multiple of the time increment. It is the time of the step with `*BOLT LOAD`, the bolt stays locked in the following steps. Several bolts can have different tightening times or be tightened in different steps.
* `*BOLT LOAD` is not an Abaqus keyword (Abaqus uses several steps with `*CLOAD` and `*BOUNDARY, FIXED`).

## 3. Example: M10 through bolt with two aluminium plates

Quarter model, 936 nodes in the input file, 558 C3D8 elements, frictionless mortar contact at head, nut and between the plates. Shank diameter 10 mm, hole 11 mm, bearing diameter 16 mm, plates 2 x 10 mm with outer diameter 40 mm, `E` = 210000 / 70000 N/mm^2. `F_V` = 28 kN, `F_A` = 16 kN at the bearing surfaces of head and nut (load introduction factor `n = 1`). All values below are for the full joint (4 x model).

| | FE | VDI 2230 | deviation |
|---|---|---|---|
| bolt resilience `delta_S` [mm/N] | 1.871e-6 | 1.819e-6 | +2.8 % |
| plate resilience `delta_P` [mm/N] | 1.266e-6 | 1.312e-6 | -3.5 % |
| load factor `Phi = (F_S - F_V)/F_A` | 0.427 | 0.419 | +1.9 % |
| bolt force `F_S` [N] | 34832 | 34706 | +0.4 % |
| clamp force `F_K` [N] | 18832 | 18706 | +0.7 % |

FE resiliences from the strain energies after tightening, `delta = 2 U/F_V^2`. VDI values: `docs/evaluate_vdi2230.py` (shank without thread, 0.5 d for head and for nut, deformation cone).

Checks:
* energy: tightening work 1242.5 Nmm, stored 1242.9 Nmm (bolt 733.3, plates 496.3, penalty contact 13.3)
* reciprocity (Betti): `Phi` predicted from the tightening stage alone, `-g/delta` with the relative displacement `g` of the bearing surfaces: 0.4273, computed in the operating stage: 0.4270
* equilibrium: `F_S - F_K = F_A`, no reaction at the axial support

## 4. Notes on modelling

* Before tightening, the parts are only connected by contact. The example uses an initial overlap of 1e-5 mm, so that all contacts are active in the first iteration.
* With matching meshes use `TYPE=SURFACE TO SURFACE` contact. With node-to-surface contact the slave nodes lie on the edges of the master faces and the Newton iteration did not converge in this example.
* If the operating load opens the joint completely, a loose plate has no support any more and the system becomes singular.
