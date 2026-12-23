# Theorem 5. Exact rational arithmetic. Coordinates (t, phi, r, x = cos theta), F = 1 - 2M/r, f = -b^2 + dr^2 + r^2 dOmega^2, b = lam dt + C dr,
# C = s sqrt(2M/r) sqrt(lam^2 - F)/F. lam(t, r) constant or a solution of lam_r = C_lam(r, lam) lam_t (the envelope family).
from series import Q, Ring, S, riemann, jets, Report
T = Ring((3, 3), 3); T3 = Ring((2, 2, 2), 2)
def lift(p): return S(T3, {(i, j, 0): c for (i, j), c in p.c.items() if i + j <= 2})      # series in (t, r) as a series in (t, r, x)
def solution(lam0, tau, slope, M, s, wrong=0):
    """power series of lam in (t, r - r0): lam(t, r0) = lam0 + slope t + t^2/7, 2M/r0 = tau^2; the equation is solved order by order"""
    t, r = T.var(0, 0), T.var(1, 2*M/tau**2); lam = lam0 + t*slope + (t*t/7 if slope else 0)
    for _ in range(3):
        h = 2*M/r; Cl = (h.sqrt()*lam/(lam*lam - 1 + h).sqrt()/(1 - h))*s; rhs = Cl*lam.d(0)*(1 + wrong)
        lam = lam0 + t*slope + (t*t/7 if slope else 0) + sum((T.const(rhs.at(i, j)/(j + 1))*mon(t, i)*mon(r - r.at(), j + 1) for i in range(3) for j in range(3 - i)), T.const(0))
    return t, r, lam
def mon(x, n):
    o = T.const(1)
    for _ in range(n): o = o*x
    return o
def forms(lam0, tau, slope, M, s, wrong=0):
    t, r, lam = solution(lam0, tau, slope, M, s, wrong); h = 2*M/r; F = 1 - h; C = (h*(lam*lam - F)).sqrt()/F*s
    vv = {(0, 0): lam*lam - F, (0, 2): lam*C, (2, 2): 1/F + C*C - 1}          # g - f = v v
    rank = (vv[0, 0]*vv[2, 2] - vv[0, 2]*vv[0, 2]).c; norm = (-1*vv[0, 0]/F + F*vv[2, 2] - (1 - lam*lam)); closed = (lam.d(1) - C.d(0)).c
    return lam, C, r, rank, norm, {m: c for m, c in closed.items() if sum(m) < 3}
def curvature_of_f(lam, C, r, x0):
    l, c, R = lift(lam), lift(C), lift(r); x = T3.var(2, x0); Z = T3.const(0); s2 = 1 - x*x
    f = [[-1*l*l, Z, -1*l*c, Z], [Z, R*R*s2, Z, Z], [-1*l*c, Z, 1 - c*c, Z], [Z, Z, Z, R*R/s2]]
    Rm, _ = riemann(*jets(f, (0, 2, 3))); return any(v != 0 for a in Rm for b in a for d in b for v in d)
if __name__ == '__main__':
    rep = Report(); M = Q(1); par = [(Q(5, 4), Q(9, 16)), (Q(5, 3), Q(5, 9)), (Q(4, 5), Q(3, 4))]   # lam0, tau: sqrt(lam0^2 - 1 + tau^2) rational
    ok = okn = okc = okf = oke = True
    for lam0, tau in par:
        for s in (1, -1):
            for slope in (0, Q(2, 3)):
                lam, C, r, rank, norm, closed = forms(lam0, tau, slope, M, s); ok &= not rank; okn &= all(sum(m) >= 3 for m in norm.c); okc &= not closed
                okf &= not curvature_of_f(lam, C, r, Q(1, 3)); oke &= (lam.d(1).at() != 0) == (slope != 0)
    rep.check('g - f = v v has rank one', ok)
    rep.check('g(v, v) = 1 - lam^2, so v is timelike for lam > 1, null for lam = 1 and spacelike for lam < 1', okn)
    rep.check('b is closed, for constant lam and for lam(t, r) of the envelope family', okc)
    rep.check('the curvature tensor of f vanishes (12 cases)', okf)
    rep.check('the envelope solutions depend on t and on r', oke)
    lam, C, r, rank, norm, closed = forms(Q(5, 4), Q(9, 16), Q(2, 3), M, 1, wrong=Q(1, 10))
    rep.check('control: lam(t, r) that does not satisfy the equation: b not closed and f not flat', bool(closed) and curvature_of_f(lam, C, r, Q(1, 3)))
    rep.end()
