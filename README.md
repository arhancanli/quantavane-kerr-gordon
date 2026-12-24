# Obstructions to a Gordon form of the Kerr metric

**Arhan Canli** (Quantavane). Preprint, version 1.2, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

A metric is in Gordon form if it is g = f + v⊗v with f flat and v a timelike one-form. This is the metric seen by light in a moving medium, and up to a factor the metric seen by sound in a relativistic fluid. The Schwarzschild metric has such a form. For the Kerr metric of a rotating black hole Liberati, Tricella and Visser found two approximate ones in 2018 and suggested that an exact one exists ([arXiv:1803.03933](https://arxiv.org/abs/1803.03933)).

The paper proves that several classes of such forms do not exist. It does **not** prove that Kerr has no Gordon form.

## Results
Kerr with M ≠ 0 and a ≠ 0, on any open set, however small. "Free of vorticity" means v ∧ dv = 0.

**Theorem 1.** Kerr is not f ± v⊗v with f flat and v free of vorticity. No symmetry is assumed, and v can be timelike, spacelike or null. For closed v this was known: f ± v⊗v is then the metric of a hypersurface of a flat space of five dimensions, and by a theorem of E. Kasner (1921) a vacuum metric that is not flat has no such embedding. That theorem holds for every vacuum metric, not only for Kerr. What Theorem 1 adds is the case v ∧ dv = 0 with dv ≠ 0.

**Theorem 2.** Let v, with or without vorticity, be invariant under the two Killing fields, the axial one acting on f as a rotation and the stationary one as a translation plus a uniform rotation. Then the Kerr-Schild form, with v null, is the only one.

Theorem 2 excludes an exact form inside the ansatz of Liberati, Tricella and Visser. Proposition 9 shows that within this ansatz their approximate form for slow rotation does not extend to second order in a.

**Theorem 3.** Let v, with or without vorticity, be of class C³ and invariant under the two Killing fields, on a connected open set that contains a point of the axis. Then the Kerr-Schild form is the only one. Nothing is assumed about the action of the Killing fields on f.

**Theorem 4.** Kerr is not Ω²(f ± v⊗v) with v free of vorticity, if Ω and v are invariant under the two Killing fields and the axial one acts on f as a rotation. If the open set meets the axis, the last assumption holds automatically.

**Theorem 5.** For Schwarzschild all forms with v timelike and free of vorticity are listed. Besides the known ones there is a family that is not steady.

## The idea of Theorem 1
If v is free of vorticity, it is orthogonal to a family of hypersurfaces. The metrics g and f induce the same geometry on them, and only the length of the unit normal is different. The Gauss and Codazzi equations then show that the Pontryagin density \*RR of g is zero if g is a vacuum metric. For Kerr it is a multiple of the imaginary part of (r + i a cos θ)⁶, which is not zero on any open set.

## The idea of Theorem 3
At the axis the axial field must act on f as a rotation. Then the stationary field acts as a translation or as a boost, up to a rotation. Theorem 2 covers the translation. For the boost the equations on the axis are ordinary differential equations in r with rational coefficients. Their solutions would have to be algebraic functions of r, and no such function has a consistent expansion at r = ∞. The open set itself can be small.

## What this says about fluids
Theorem 4 says: a steady, irrotational flow of a relativistic perfect fluid in Minkowski space that is axisymmetric about the axis of Kerr never has the sound cones of a piece of Kerr, whatever its density and its speed of sound. That the two axes agree is automatic if the piece meets the axis or contains a whole circle around it.

It does not say that rotating analogue black holes are impossible. They exist, but the standard examples do not have the metric of Kerr. It says nothing about flows with vorticity, unsteady flows, anisotropic media, approximate models or the equatorial plane alone, which can be modelled (Visser and Weinfurtner, [arXiv:gr-qc/0409014](https://arxiv.org/abs/gr-qc/0409014)). For the usual acoustic metric of a Newtonian fluid the obstruction is known from the work on conformally flat slices of Kerr by Garat and Price, Valiente Kroon, and De Felice et al. It is not a result of this paper.

Theorems 1 to 3 are about the metric itself, without a free factor in front. For sound and light only the cones matter, so these theorems do not exclude steady flows with vorticity as models of the light cones of Kerr.

## What stays open
- The form f ± v⊗v with vorticity, if v is not invariant under both Killing fields.
- The same with invariant v on open sets that do not meet the axis, if the stationary field acts on f as a boost, or as a boost plus a rotation. (On connected open sets that meet the axis, Theorem 3 leaves only the Kerr-Schild form.)
- Invariant forms on open sets away from the axis on which the axial field does not act as a rotation of f.
- The conformal form with vorticity, even if it is steady and axisymmetric.
- The conformal form without vorticity, if Ω or v is not invariant, or if the axial field does not act as a rotation.

## Credits
That vorticity is needed was concluded by Liberati, Tricella and Visser from their approximate forms. Theorems 1 and 4 prove it in the classes stated there. The steady forms of Schwarzschild with constant speed of light are due to Rosquist ([arXiv:gr-qc/0309104](https://arxiv.org/abs/gr-qc/0309104)). The case of closed v in Theorem 1 follows from a theorem of E. Kasner (Amer. J. Math. 43 (1921) 126), as quoted in Paston and Sheykin ([arXiv:1306.4826](https://arxiv.org/abs/1306.4826)); we could not open Kasner's article. Apart from this case we found no earlier proof of Theorems 1 to 4. The search is described in Section 1.3 of the paper; it was limited.

## Versions
- **1.2** (24 December 2026): wording only; no statement, proof, number or program is changed.
- **1.1** (24 December 2026): Kasner's theorem is credited. The theorems, the proofs and the programs are unchanged.
- **1.0** (23 December 2026): first version.

## Programs
Details are in `programs/README.txt`. Exact rational arithmetic, Python without other packages, about one second each. The proofs do not depend on the programs, apart from one sentence on the near-null form for a = 3M/5.

| Program | What it does |
|---|---|
| `hypersurface_identity.py` | the identity behind Theorem 1 for random v, and the Pontryagin density of Kerr from the full curvature tensor |
| `steady_forms.py` | the necessary condition of Theorem 2, its leading terms for large r, and the series of Proposition 9 |
| `axis_forms.py` | the equations on the axis behind Theorem 3, the null case, and the expansions for large r |
| `conformal_forms.py` | the two conditions in the proof of Theorem 4 |
| `schwarzschild_forms.py` | the forms of Theorem 5 with the full curvature tensor |
| `series.py` | power series and curvature, used by the five programs |

## Status
Not peer reviewed. The proofs have not been formalized in a proof assistant. Artificial intelligence was used for assistance. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
