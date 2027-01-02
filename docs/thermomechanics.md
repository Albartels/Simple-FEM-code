# Thermomechanical coupling

Linear elasticity with thermal expansion and heat conduction, small strains. The
temperature is an additional dof of every node (`ndf = ndm+1`), both fields are
solved together in one Newton iteration (monolithic). Available for `CPE4`, `C3D8`,
`C3D4` and `C3D10`, in tensor and in Voigt notation.

## Input

```
*MATERIAL, NAME=STEEL
*ELASTIC
210000., 0.3
*EXPANSION
1.2e-5
*CONDUCTIVITY
50.
*DENSITY
7.85e-9
*SPECIFIC HEAT
4.6e8
*INITIAL CONDITIONS, TYPE=TEMPERATURE
ALL, 20.
*STEP
*COUPLED TEMPERATURE-DISPLACEMENT
0.5, 15.
*BOUNDARY
X0, 11, 11, 120.
*CFLUX
X1, 11, 10.
*END STEP
```

| Keyword | Meaning |
|---|---|
| `*CONDUCTIVITY` | conductivity k; activates the temperature dof. All sections need it |
| `*EXPANSION` | expansion coefficient alpha (default 0). The thermal strain is zero at the initial temperature |
| `*DENSITY`, `*SPECIFIC HEAT` | heat capacity `rho c`, only required for transient steps |
| `*INITIAL CONDITIONS, TYPE=TEMPERATURE` | initial temperature (default 0) |
| `*COUPLED TEMPERATURE-DISPLACEMENT [, STEADY STATE]` | replaces `*STATIC`. The time is the physical time. `STEADY STATE`: no heat capacity |
| `*BOUNDARY` with dof 11 | prescribed temperature, without amplitude ramped from the current temperature |
| `*CFLUX` with dof 11 | heat flow into a node |
| `*PHYSICAL CONSTANTS, ABSOLUTE ZERO=-273.15` | activates the thermoelastic coupling, see below |

A surface without boundary condition is insulated. `*CONDUCTIVITY` with the value 0 gives
an adiabatic calculation.

**Units** have to be consistent. With mm, N, s, t: stress in MPa, k in mW/(mm K) = W/(m K),
density in t/mm³, specific heat in mJ/(t K), heat flow in mW.

## Equations

With the bulk modulus $K$ and the initial temperature $\theta_I$:

```math
\boldsymbol\sigma=\mathbb C:\boldsymbol\varepsilon-3K\alpha\,(\theta-\theta_I)\,\mathbf I,
\qquad \mathbf q=-k\,\nabla\theta
```

First law of thermodynamics (local form):

```math
\rho c\,\dot\theta=-\mathrm{div}\,\mathbf q
+\theta_{abs}\,\frac{\partial\boldsymbol\sigma}{\partial\theta}:\dot{\boldsymbol\varepsilon}
=-\mathrm{div}\,\mathbf q-3K\alpha\,\theta_{abs}\,\mathrm{tr}\,\dot{\boldsymbol\varepsilon}
```

The last term is the thermoelastic coupling (Gough-Joule effect: a metal cools under
elastic tension, steel by about 0.1 K per 100 MPa). It contains the absolute temperature
and is only active with `*PHYSICAL CONSTANTS`, otherwise it is neglected (as in Abaqus).

The time integration is implicit Euler. The weak form gives the residuals of node $a$:

```math
\mathbf r^u_a=-\int\boldsymbol\sigma\,\nabla N_a\,dV+\int N_a\mathbf b\,dV+\mathbf F_a
```

```math
r^\theta_a=-\int k\,\nabla\theta\cdot\nabla N_a\,dV
-\int N_a\Big(\rho c\,\frac{\Delta\theta}{\Delta t}
+3K\alpha\,\theta_{abs}\frac{\mathrm{tr}\,\Delta\boldsymbol\varepsilon}{\Delta t}\Big)dV+Q_a
```

The element stiffness contains all four blocks ($\mathbf K_{uu}$, $\mathbf K_{u\theta}$,
$\mathbf K_{\theta u}$, $\mathbf K_{\theta\theta}$) and is nonsymmetric. Both sparse
solvers work with nonsymmetric matrices.

## Changes in the code

| File | Change |
|---|---|
| `element_thermoelastic.py`, `element_thermoelastic_voigt.py` | new elements (`Element_type` 9 and 10) |
| `thermal_expansion.py` | thermal stress coefficient and first law, used by both |
| `help_functions.py` | `local_dof`: dof number of the input (1-3, 11) to the position at the node. In 3D the 4th position is the temperature, dof 4 is still a rotation of a reference node |
| `assembly.py` | passes the last converged dofs, the initial temperature and `dt` |
| `read_inp.py`, `FEM.py`, output | keywords, initial temperature, `Temperature` and `Heat_Flux` |

Models without `*CONDUCTIVITY` have the same dofs and matrices as before.

## Combination with other features

- Ties and pre-tension sections: the temperature is continuous.
- Couplings: only displacements and rotations, no heat flow through the reference node.
- Contact (with and without friction): works mechanically. Frictional heat and heat transfer
  between the surfaces are available for the node-to-segment (2D), node-to-surface (3D) contact and rigid surfaces (`*GAP HEAT
  GENERATION`, `*GAP CONDUCTANCE`), see [`heat_sources.md`](heat_sources.md). Otherwise the
  contact surfaces are insulated, a note is printed.
- Trusses and springs are not possible in a thermomechanical model (error message).

## Verification

| Test | Result |
|---|---|
| Element stiffness against central differences, transient, steady state, with and without thermoelastic coupling | agree (tolerance 1e-7) |
| Tensor against Voigt notation | agree up to round-off |
| `thermo_bar_3d.inp`: sudden heating | t = 15 s: 41.68 (series solution: 41.99), stress -80.6 (-81.1); steady state exact |
| `thermo_bimetal_3d.inp`: deflection in the steady state | -0.606 to -0.611 (Timoshenko: -0.609) |
| Free expansion, fully constrained expansion | exact |
| Insulated block with `*CFLUX` | stored heat = supplied heat |
| Thermoelastic cooling | analytical solution |
| Heat flow through a tie with non-matching meshes | linear temperature (patch test) |

## Notes

- The tolerance of `*SOLVER CONTROLS` is the norm of the complete residual, i.e. of forces
  and heat flows together. The units above give similar orders of magnitude.
- For a sudden temperature change and small time increments (`dt < rho c h^2/(6 k)`, h:
  element size) the temperature can oscillate slightly (consistent heat capacity matrix).
- Constant material parameters, no convection or radiation, no heat sources inside the volume.
