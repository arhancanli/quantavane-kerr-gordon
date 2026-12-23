# Theorem 3. Exact rational arithmetic. Coordinates (r, y), y = sin^2(theta).
# g = Omega^2 (f + eps v v), v_t : v_phi = m : 1 constant, v = N (m dt + dphi + dU), d_phi = k (rotation of f), d_t = W d_phi + xi, xi a translation or a boost.
# Case dU != 0 needs d(g_tp/g_pp) ^ d(g_tt/g_pp) = 0.  Case dU = 0 needs |d ln(a1/b1)|^2 = 4 k^2/a1 + 4 beta^2/b1 with constants k^2, beta^2.
import random
from series import Q, det, Report
from steady_forms import bl, T
def wedge(m):
    p, q = m[1]/m[2], m[0]/m[2]; return p.d(0).at()*q.d(1).at() - p.d(1).at()*q.d(0).at()
def terms(m, W, d):
    """(|d ln(a1/b1)|^2, 4/a1, 4/b1) with a1 = g_pp - C/d, b1 = d C - D, C = g_tp - W g_pp, D = g_tt - 2 W g_tp + W^2 g_pp, d = m - W"""
    tt, tp, pp, (irr, iry, iyy) = m; C = tp - W*pp; D = tt - 2*W*tp + W*W*pp; a1 = pp - C/d; b1 = d*C - D
    A, B = [a1.d(i)/a1 - b1.d(i)/b1 for i in (0, 1)]; return (irr*A*A + 2*iry*A*B + iyy*B*B).at(), 4/a1.at(), 4/b1.at()
def fit(rows):
    """solve for k^2, beta^2 at two points, return them and the rest at the third"""
    (l1, x1, y1), (l2, x2, y2), (l3, x3, y3) = rows; z = x1*y2 - x2*y1; k, b = (l1*y2 - l2*y1)/z, (x1*l2 - x2*l1)/z; return k, b, l3 - k*x3 - b*y3
def model_flow(p, c2, W, d, eps):         # dU != 0: N and U depend on rho = x only, free conformal factor E(x, z) = Omega^-2; (r, y) part not needed
    x, z = T.var(0, p[0]), T.var(1, p[1]); N = 1 + x*x/5; m = W + d; E = 1 + x*z/3 + z*z; Y = x*x
    return (Y*W*W - c2 + N*N*(m*m*eps))/E, (Y*W + N*N*(m*eps))/E, (Y + N*N*eps)/E, None
def model_static(p, k2, b2, W, d, eps, wedge_sign):  # dU = 0: f = wedge_sign*(-b2 z^2 dt^2 + dz^2) + dx^2 + k2 x^2 (dphi + W dt)^2, N(x, z) and E(x, z) free
    x, z = T.var(0, p[0]), T.var(1, p[1]); N = 1 + x*x/5 + x*z/3; m = W + d; E = 1 + x*z/3 + z*z; Y = x*x*k2; X = z*z*(b2*wedge_sign) if b2 else T.const(2)     # b2 = 0: translation, X constant
    return (Y*W*W - X + N*N*(m*m*eps))/E, (Y*W + N*N*(m*eps))/E, (Y + N*N*eps)/E, (E, T.const(0), E*wedge_sign)
if __name__ == '__main__':
    rep = Report(); rnd = random.Random(5); M = Q(1)
    rep.check('control, dU not 0: a model flow has wedge 0', all(wedge(model_flow((Q(3, 2), Q(1, 4)), c2, W, d, eps)) == 0 for c2, W, d, eps in ((Q(2), Q(1, 3), Q(1, 2), 1), (Q(-1), Q(-2), Q(3), -1))))
    P3 = ((Q(2), Q(1)), (Q(3), Q(1, 2)), (Q(5, 2), Q(4)))
    ok = True
    for k2, b2, W, d, eps, ws in ((Q(1), Q(4, 9), Q(1, 3), Q(1, 2), 1, 1), (Q(4), Q(2), Q(-1), Q(3), -1, 1), (Q(1), Q(5), Q(0), Q(1), 1, -1), (Q(9, 4), Q(0), Q(2), Q(-1, 3), 1, 1)):
        ok &= fit([terms(model_static(p, k2, b2, W, d, eps, ws), W, d) for p in P3]) == (k2, b2, 0)
    rep.check('control, dU = 0: k^2 and beta^2 of four model metrics are recovered and the rest is 0 (boosts with both kinds of wedge, one translation)', ok)
    rep.check('control: the same model with a wrong W or d gives a rest that is not 0', all(fit([terms(model_static(p, Q(1), Q(4, 9), Q(1, 3), Q(1, 2), 1, 1), W, d) for p in P3])[2] != 0 for W, d in ((Q(1, 4), Q(1, 2)), (Q(1, 3), Q(1, 3)))))
    pt = lambda: (rnd.choice([Q(1, 2), Q(3, 2), Q(4), Q(9), Q(-5, 2)]) + Q(rnd.randint(0, 9), 97), Q(rnd.randint(1, 9), 10)); A = [Q(1, 3), Q(3, 5), Q(1), Q(7, 4), Q(-2, 3)]
    rep.check('Kerr, dU not 0: the wedge is not 0 at 40 random points', all(wedge(bl(*pt(), M, rnd.choice(A))) != 0 for _ in range(40)))
    ok = True
    for a in A:                           # near the axis: wedge * y^2 -> w'(r) Delta/R2^2 with w = -2 M a r/R2^2
        r, y = Q(3), Q(1, 10**9); R2 = r*r + a*a; w1 = -2*M*a*(a*a - 3*r*r)/R2**3; ok &= abs(wedge(bl(r, y, M, a))*y*y/(w1*(R2 - 2*M*r)/R2**2) - 1) < Q(1, 10**6)
    rep.check('Kerr, dU not 0: y^2 times the wedge has the stated limit on the axis', ok)
    ok = True
    for _ in range(12):
        a, W, d = rnd.choice(A), rnd.choice([Q(0), Q(1, 3), Q(-2)]), rnd.choice([Q(1), Q(-1, 2), Q(5)]); ok &= fit([terms(bl(*pt(), M, a), W, d) for _ in range(3)])[2] != 0
    rep.check('Kerr, dU = 0: no constants k^2, beta^2 fit three random points (12 cases)', ok)
    ok = True
    for a, W, d in ((Q(3, 5), Q(0), Q(1)), (Q(1), Q(1, 3), Q(-1, 2)), (Q(7, 4), Q(-2), Q(5))):
        r, y = Q(3), Q(1, 10**9); R2 = r*r + a*a; l, x, z = terms(bl(r, y, M, a), W, d); A0 = R2*(1 + W/d) + 2*M*a*r/(d*R2)
        ok &= abs(l*y*R2/4 - 1) < Q(1, 10**6) and abs(x*y*A0/4 - 1) < Q(1, 10**6) and abs(z) < 10**4
    rep.check('Kerr, dU = 0: the 1/y terms on the axis are 4/R2 on the left and 4 k^2/A_0(r) on the right', ok)
    rows = []                             # both Killing fields translations: g_pp, g_tt, g_tp, 1, det are linearly independent functions
    for p in ((4, Q(1, 3)), (9, Q(3, 4)), (3, Q(1, 2)), (5, Q(1, 7)), (7, Q(4, 5))): tt, tp, pp, _ = bl(Q(p[0]), p[1], M, Q(3, 5)); t, m, f = tt.at(), tp.at(), pp.at(); rows.append([f, t, m, Q(1), t*f - m*m])
    rep.check('Kerr, remark on two translations: g_pp, g_tt, g_tp, 1 and the determinant are linearly independent', det(rows) != 0)
    rep.end()
