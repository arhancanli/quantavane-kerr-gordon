# Obstructions to a Gordon form of the Kerr metric

**Arhan Canli** (Quantavane). Preprint, version 1.0, 23 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

A metric is in Gordon form if it is g = f + v⊗v with f flat and v a timelike one-form. This is the metric seen by light in a moving medium, and up to a factor the metric seen by sound in a relativistic fluid. The Schwarzschild metric has such a form. For the Kerr metric of a rotating black hole Liberati, Tricella and Visser found two approximate ones in 2018 and asked for an exact one ([arXiv:1803.03933](https://arxiv.org/abs/1803.03933)).

The paper proves that several classes of such forms do not exist. It does **not** prove that Kerr has no Gordon form.

## Results
Kerr with M ≠ 0 and a ≠ 0, on any open set, however small. "Free of vorticity" means v ∧ dv = 0.

**Theorem 1.** Kerr is not f ± v⊗v with f flat and v free of vorticity. No symmetry is assumed, and v can be timelike, spacelike or null.

**Theorem 2.** Let v, with or without vorticity, be invariant under the two Killing fields, the axial one acting on f as a rotation and the stationary one as a translation plus a uniform rotation. Then the Kerr-Schild form, with v null, is the only one.

This excludes an exact form inside the ansatz of Liberati, Tricella and Visser. Proposition 8 shows that their approximate form for slow rotation does not extend to second order in a.

**Theorem 3.** Kerr is not Ω²(f ± v⊗v) with v free of vorticity, if Ω and v are invariant under the two Killing fields and the axial one acts on f as a rotation. If the open set meets the axis, the last assumption holds automatically.

**Theorem 4.** For Schwarzschild all forms with v timelike and free of vorticity are listed. Besides the known ones there is a family that is not steady.

## The idea of Theorem 1
If v is free of vorticity, it is orthogonal to a family of hypersurfaces. The metrics g and f induce the same geometry on them, and only the length of the unit normal is different. The Gauss and Codazzi equations then show that the Pontryagin density \*RR of g is zero if g is a vacuum metric. For Kerr it is a multiple of the imaginary part of (r + i a cos θ)⁶, which is not zero on any open set.

## What this says about fluids
Theorem 3 says: a steady, axisymmetric, irrotational flow of a relativistic perfect fluid on flat spacetime never has the sound cones of a piece of Kerr, whatever its density and its speed of sound.

It does not say that rotating analogue black holes are impossible. They exist; they are not Kerr. It says nothing about flows with vorticity, unsteady flows, anisotropic media, approximate models or the equatorial plane alone, which can be modelled (Visser and Weinfurtner, [arXiv:gr-qc/0409014](https://arxiv.org/abs/gr-qc/0409014)). For the usual acoustic metric of a Newtonian fluid the obstruction is known from the work on conformally flat slices of Kerr by Garat and Price, Valiente Kroon, and De Felice et al. It is not a result of this paper.

## What stays open
- The form f ± v⊗v with vorticity, if v is not invariant under both Killing fields.
- The same with invariant v, if the stationary field acts on f as a boost, or as a boost plus a rotation. On open sets that meet the axis this is the only invariant case left.
- Invariant forms on open sets away from the axis on which the axial field does not act as a rotation of f.
- The conformal form with vorticity, even if it is steady and axisymmetric.
- The conformal form without vorticity, if Ω or v is not invariant, or if the axial field does not act as a rotation.

## Credits
That vorticity is needed was concluded by Liberati, Tricella and Visser from their approximate forms. Theorems 1 and 3 prove it in the classes stated there. The steady forms of Schwarzschild with constant speed of light are due to Rosquist ([arXiv:gr-qc/0309104](https://arxiv.org/abs/gr-qc/0309104)). We found no earlier proof of Theorems 1 to 3. The search is described in Section 1.3 of the paper; it was limited.

## Programs
Details are in `programs/README.txt`. Exact rational arithmetic, Python without other packages, about one second. The proofs do not depend on the programs, apart from one sentence on the near-null form for a = 3M/5.

| Program | What it does |
|---|---|
| `hypersurface_identity.py` | the identity behind Theorem 1 for random v, and the Pontryagin density of Kerr from the full curvature tensor |
| `steady_forms.py` | the necessary condition of Theorem 2, its leading terms for large r, and the series of Proposition 8 |
| `conformal_forms.py` | the two conditions in the proof of Theorem 3 |
| `schwarzschild_forms.py` | the forms of Theorem 4 with the full curvature tensor |
| `series.py` | power series and curvature, used by the four programs |

## Status
Not peer reviewed. The proofs have not been formalized in a proof assistant. Artificial intelligence was used for assistance. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
