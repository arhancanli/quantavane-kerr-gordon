# Truncated power series with exact rational coefficients, and the curvature tensor of a metric given by its 2-jet at a point.
# Shared by the four programs. No floating point.
from fractions import Fraction as Q

class Ring:
    """Power series in len(top) variables. Exponent i is at most top[i]; the exponents in 'joint' add up to at most total."""
    def __init__(self, top, total, joint=None):
        self.n = len(top); joint = range(self.n) if joint is None else joint; mons = [()]
        for t in top: mons = [m + (k,) for m in mons for k in range(t + 1)]
        self.mons = sorted((m for m in mons if sum(m[i] for i in joint) <= total), key=sum); ok = set(self.mons)
        self.pairs = {m: [(p, tuple(a - b for a, b in zip(m, p))) for p in self.mons if all(a >= b for a, b in zip(m, p))] for m in self.mons}
        self.zero = (0,)*self.n; self.ok = ok
    def const(self, c): return S(self, {self.zero: Q(c)})
    def var(self, i, at): e = [0]*self.n; e[i] = 1; return S(self, {self.zero: Q(at), tuple(e): Q(1)})

class S:
    __slots__ = ('R', 'c')
    def __init__(s, R, c): s.R = R; s.c = {m: v for m, v in c.items() if v != 0}
    def lift(s, o): return o if isinstance(o, S) else s.R.const(o)
    def __add__(s, o):
        o = s.lift(o); d = dict(s.c)
        for m, v in o.c.items(): d[m] = d.get(m, 0) + v
        return S(s.R, d)
    __radd__ = __add__
    def __neg__(s): return S(s.R, {m: -v for m, v in s.c.items()})
    def __sub__(s, o): return s + (-s.lift(o))
    def __rsub__(s, o): return (-s) + o
    def __mul__(s, o):
        if not isinstance(o, S): return S(s.R, {m: v*o for m, v in s.c.items()})
        a, b = s.c, o.c
        return S(s.R, {m: sum(a[p]*b[q] for p, q in s.R.pairs[m] if p in a and q in b) for m in s.R.mons})
    __rmul__ = __mul__
    def __truediv__(s, o):
        if not isinstance(o, S): return s*(1/Q(o))
        z = s.R.zero; q = {}
        for m in s.R.mons: q[m] = (s.c.get(m, 0) - sum(q[p]*o.c[r] for p, r in s.R.pairs[m] if r != z and r in o.c))/o.c[z]
        return S(s.R, q)
    def __rtruediv__(s, o): return s.lift(o)/s
    def sqrt(s):
        z = s.R.zero; r = {z: rational_sqrt(s.c[z])}
        for m in s.R.mons:
            if m != z: r[m] = (s.c.get(m, 0) - sum(r[p]*r[q] for p, q in s.R.pairs[m] if p != z and q != z))/(2*r[z])
        return S(s.R, r)
    def d(s, i): return S(s.R, {m[:i] + (m[i] - 1,) + m[i+1:]: v*m[i] for m, v in s.c.items() if m[i]})
    def at(s, *m): return s.c.get(m if m else s.R.zero, Q(0))

def rational_sqrt(x):
    from math import isqrt
    x = Q(x); a, b = isqrt(x.numerator), isqrt(x.denominator); assert a*a == x.numerator and b*b == x.denominator, 'not a square'
    return Q(a, b)

R4 = range(4)
def inverse(m):
    n = len(m); a = [[Q(x) for x in m[i]] + [Q(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if a[i][c] != 0); a[c], a[p] = a[p], a[c]; x = a[c][c]; a[c] = [v/x for v in a[c]]
        for i in range(n):
            if i != c and a[i][c] != 0: f = a[i][c]; a[i] = [u - f*v for u, v in zip(a[i], a[c])]
    return [row[n:] for row in a]
def det(m):
    a = [[Q(x) for x in r] for r in m]; d = Q(1); n = len(a)
    for c in range(n):
        p = next((i for i in range(c, n) if a[i][c] != 0), None)
        if p is None: return Q(0)
        if p != c: a[c], a[p] = a[p], a[c]; d = -d
        d *= a[c][c]
        for i in range(c + 1, n): f = a[i][c]/a[c][c]; a[i] = [u - f*v for u, v in zip(a[i], a[c])]
    return d
PAIRS = [(0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2)]
def riemann(g0, d1, d2):
    """R_abcd for all indices. g0[a][b]; d1[c][a][b] = d_c g_ab; d2[c][d][a][b]."""
    gi = inverse(g0); G = [[[(d1[b][e][c] + d1[c][e][b] - d1[e][b][c])/2 for c in R4] for b in R4] for e in R4]
    GU = [[[sum(gi[e][f]*G[f][b][c] for f in R4 if gi[e][f] != 0) for c in R4] for b in R4] for e in R4]
    out = [[[[Q(0)]*4 for _ in R4] for _ in R4] for _ in R4]
    for i, (a, b) in enumerate(PAIRS):
        for c, d in PAIRS[i:]:
            v = (d2[b][c][a][d] + d2[a][d][b][c] - d2[a][c][b][d] - d2[b][d][a][c])/2 + sum(GU[e][b][c]*G[e][a][d] - GU[e][b][d]*G[e][a][c] for e in R4)
            for p, q, s in ((a, b, 1), (b, a, -1)):
                for r, t, u in ((c, d, 1), (d, c, -1)): out[p][q][r][t] = s*u*v; out[r][t][p][q] = s*u*v
    return out, gi
def jets(g, where):
    """2-jet of a metric whose entries are series; where[k] = coordinate index of series variable k (order 2 is enough)."""
    n = g[0][0].R.n; Z = [[Q(0)]*4 for _ in R4]; g0 = [[g[a][b].at() for b in R4] for a in R4]
    d1 = [Z]*4; d2 = [[Z]*4 for _ in R4]
    for i in range(n):
        d1[where[i]] = [[g[a][b].d(i).at() for b in R4] for a in R4]
        for j in range(n): d2[where[i]][where[j]] = [[g[a][b].d(i).d(j).at() for b in R4] for a in R4]
    return g0, d1, d2
def perm_sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i): s *= (p[i] > p[j]) - (p[i] < p[j])
    return s
def kerr(r, x, M, a, Lam=0):
    """Kerr metric (Kerr-de Sitter if Lam is not 0), coordinates (t, phi, r, x = cos theta). sqrt(-det g) = (r^2 + a^2 x^2)/Xi^2."""
    zero = r*0; s2 = 1 - x*x; rho = r*r + a*a*x*x; Dr = (r*r + a*a)*(1 - r*r*Lam/3) - 2*M*r; Dx = 1 + x*x*(a*a*Q(Lam)/3); Xi = 1 + a*a*Q(Lam)/3
    k = 1/(rho*Xi*Xi); R2 = r*r + a*a
    tt = (s2*Dx*(a*a) - Dr)*k; tp = (Dr*s2*a - R2*s2*Dx*a)*k; pp = (R2*R2*s2*Dx - Dr*s2*s2*(a*a))*k
    return [[tt, tp, zero, zero], [tp, pp, zero, zero], [zero, zero, rho/Dr, zero], [zero, zero, zero, rho/(s2*Dx)]]

class Report:
    """Collects checks; the last line of every program is one RESULT line."""
    def __init__(s): s.bad = 0; s.n = 0
    def check(s, text, ok): s.n += 1; s.bad += not ok; print(('ok      ' if ok else 'FAILED  ') + text)
    def end(s):
        import sys
        print('RESULT ALL CHECKS PASSED' if not s.bad else 'RESULT %d OF %d CHECKS DID NOT PASS' % (s.bad, s.n)); sys.exit(1 if s.bad else 0)
