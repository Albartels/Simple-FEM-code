# J2 plasticity with multilinear isotropic hardening

Small strain theory, associated flow rule, von Mises yield condition. Available
for `CPE4`, `C3D8`, `C3D4` and `C3D10`, in tensor and in Voigt notation.

## Input

```
*MATERIAL, NAME=STEEL
*ELASTIC
210000., 0.3
*PLASTIC
240., 0.
300., 0.01
350., 0.0265
370., 0.1
```

Every data line of `*PLASTIC` is a point `sigma, eps_p` of the hardening curve
(yield stress, equivalent plastic strain). The first point has `eps_p = 0`, the
curve is linear between the points and constant behind the last one (as in
Abaqus). One single point is ideal plasticity. A decreasing yield stress is an
error, because softening gives mesh dependent results. Trusses (`T1D2`, `T3D2`)
with `*PLASTIC` are not supported.

## Equations

Additive split and elastic law with the bulk modulus $K$ and the shear modulus $G$:

```math
\boldsymbol\varepsilon=\boldsymbol\varepsilon^e+\boldsymbol\varepsilon^p,\qquad
\boldsymbol\sigma=K\,\mathrm{tr}(\boldsymbol\varepsilon)\mathbf I
 +2G\,\mathrm{dev}(\boldsymbol\varepsilon-\boldsymbol\varepsilon^p)
```

Yield condition and flow rule:

```math
\Phi=q-\sigma_y(p)\le0,\quad q=\sqrt{\tfrac32}\,\lVert\mathbf s\rVert,\quad
\dot{\boldsymbol\varepsilon}^p=\dot p\,\tfrac32\,\frac{\mathbf s}{q},\quad
\mathbf s=\mathrm{dev}\,\boldsymbol\sigma
```

Implicit Euler scheme (radial return) with the trial stress
$\mathbf s^{tr}=2G\,\mathrm{dev}(\boldsymbol\varepsilon_{n+1}-\boldsymbol\varepsilon^p_n)$:

```math
q^{tr}-3G\,\Delta p-\sigma_y(p_n+\Delta p)=0,\qquad
\mathbf s=\Big(1-\frac{3G\,\Delta p}{q^{tr}}\Big)\mathbf s^{tr}
```

The left equation is piecewise linear and decreasing in $\Delta p$. It is solved
exactly by searching the active segment (`hardening_curve.py`), without a local
Newton iteration, also if an increment passes several points of the curve.

Consistent tangent with $\mathbf n=\mathbf s^{tr}/\lVert\mathbf s^{tr}\rVert$ and the
slope $H$ of the active segment:

```math
\mathbb C=K\,\mathbf I\otimes\mathbf I
+2G\Big(1-\frac{3G\,\Delta p}{q^{tr}}\Big)\mathbb I^{dev}
+6G^2\Big(\frac{\Delta p}{q^{tr}}-\frac1{3G+H}\Big)\mathbf n\otimes\mathbf n
```

## History variables

The existing data structure is sufficient: every element has the lists `statVar` (current iteration) and
`statVar0` (last converged increment), which are committed in `FEM.py` after
convergence. The number of state variables is now set per element:
11 + 7 per Gauss point (`element_plastic.py`).

| Index | Content |
|---|---|
| 0-8, 9 | averaged stress tensor, volume (as for the elastic elements) |
| 10 | averaged equivalent plastic strain, `Eq_Plastic_Strain` in the .vtu file |
| 11 + 7q ... | Gauss point q: `eps_p` (11, 22, 33, 12, 23, 13), `p` |

The elements always integrate from `statVar0`, so iterations and cutbacks do not
accumulate plastic strain. A singular system in a model with plasticity (limit
load) also leads to a cutback.

## B-bar method

Plastic flow is isochoric. `CPE4` and `C3D8` with full integration and the
standard strains lock: the cylinder below then carries any pressure, there is no
limit load. The plastic elements therefore use the mean volumetric strain of the
element (B-bar, as in Abaqus):

```math
\bar{\boldsymbol\varepsilon}=\boldsymbol\varepsilon
+\tfrac13\big(\overline{\mathrm{div}\,\mathbf u}-\mathrm{div}\,\mathbf u\big)\mathbf I
```

The linear elastic elements (without `*PLASTIC`) are unchanged. Hence a model
with `*PLASTIC` is slightly softer than the elastic one also below the yield
stress. `C3D4` has only one Gauss point and locks, `C3D10` is recommended for
tetrahedral meshes.

## Files

| File | Content |
|---|---|
| `src_FEM/element/hardening_curve.py` | hardening curve, scalar return mapping |
| `src_FEM/element/j2_material.py`, `j2_material_voigt.py` | material law and consistent tangent |
| `src_FEM/element/element_plastic.py`, `element_plastic_voigt.py` | elements (`Element_type` 7 and 8) |
| `tests/test_plasticity.py` | tests |
| `docs/generate_plasticity_examples.py` | generates the two examples |

## Verification

| Test | Result |
|---|---|
| Material tangent and element tangent (`CPE4`, `C3D8`, `C3D4`, `C3D10`) against central differences | agree (tolerance 1e-5) |
| Tensor against Voigt notation | agree up to round-off |
| `plasticity_uniaxial_3d.inp`: tension, unloading, reloading | agrees with the 1D solution |
| `plasticity_cylinder_2d.inp`: p = 180, radial displacement of the outer surface | 0.3 % tolerance to the solution of Hill |
| Limit load of the cylinder (Hill: 192.09) | 192.2 (16x12 elements), 192.0 (32x24 elements) |
| Newton iteration | quadratic convergence |

## Limitations

Small strains, rate-independent, isotropic hardening only (no Bauschinger
effect). The tolerance of `*SOLVER CONTROLS` is an absolute force residual: with
large forces 1e-7 can be below the round-off.
