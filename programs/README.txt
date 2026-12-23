Programs for "Obstructions to a Gordon form of the Kerr metric" (Arhan Canli, Quantavane), version 1.0

Python 3.9 or newer, no other packages. All calculations use exact rational numbers. Run everything inside this folder.
Each program needs about one second or less on one core of a laptop. The last line is RESULT ALL CHECKS PASSED, or the number of
checks that did not pass and an exit code different from zero.
./run_and_check.sh python3 PROGRAM runs a program and fails unless this line is there and every check passed.
Each program contains controls: metrics that have the form in question and must be accepted, and changed ones that must be rejected.

1. hypersurface_identity.py   Theorem 1. The identity D.H = 0 for random v without vorticity (timelike and spacelike, both signs, f flat
                              or of constant curvature); it fails for v with vorticity. The Pontryagin density of Kerr from the raw
                              curvature tensor, and for one Kerr-de Sitter metric.
2. steady_forms.py            Theorem 2 and Proposition 8. The functions q and I, the condition dI^dq = 0, the leading terms for large r,
                              the slow rotation series to second order in a, the near-null series to second order for a = 3M/5.
3. conformal_forms.py         Theorem 3. The two conditions of the proof, and the remark on two translations.
4. schwarzschild_forms.py     Theorem 4. The forms with constant lambda and samples of the envelope family; the raw curvature of f.
series.py                     Truncated power series and the curvature tensor of a 2-jet. Used by the four programs.

Names: c2, K and w1 in steady_forms.py are c, gamma = c - 1 and w_1 in the paper; e^2/(D Y) and so on as in Section 3. The output
writes E for the calligraphic E and H for chi in Proposition 8. D.H in program 1 is D^{mk} H_{mk} in Section 2.

What a program proves and what it does not: an identity checked at sample points with random data is a test of the proof on paper,
not a proof. "dI^dq is not 0" at one point is a proof that the form does not exist for these parameters, because dI^dq is a rational
function. For all parameters the proof is the one in the paper.
