# Theorem 1. Exact rational arithmetic.
# D = double dual of the curvature, H = magnetic part, both with respect to the normal n of the surfaces orthogonal to v (n = v, not normalized).
# Lemma: g = f + eps v v, f of constant curvature, v free of vorticity  =>  D.H = 0, for timelike and for spacelike v and for both signs eps.
# If g is an Einstein metric then D.H is a multiple of the Pontryagin density P = (1/2) eps^{abcd} R_abef R_cd^ef, and P is computed for Kerr.
import random
from itertools import permutations
from series import Q, R4, Ring, S, riemann, jets, kerr, perm_sign, det, inverse, Report, rational_sqrt
EPS = [(p, perm_sign(p)) for p in permutations(range(4))]
def raise_all(T, gi):
    for _ in range(4):      # raise the first index and rotate
        T = [[[[sum(gi[a][e]*T[e][b][c][d] for e in R4 if gi[a][e] != 0) for a in R4] for d in R4] for c in R4] for b in R4]
    return T
def raise2(T, gi):          # T_abcd -> T_ab^cd
    U = [[[[sum(gi[c][e]*T[a][b][e][d] for e in R4 if gi[c][e] != 0) for d in R4] for c in R4] for b in R4] for a in R4]
    return [[[[sum(gi[d][e]*U[a][b][c][e] for e in R4 if gi[d][e] != 0) for d in R4] for c in R4] for b in R4] for a in R4]
def invariants(R, gi, n, vol):
    """vol = sqrt(|det g|). Returns P, D.H, E.H for the covector n (indices of n raised with g where needed)."""
    M = raise2(R, gi)       # R_ab^cd
    lam = Q(1)/vol
    P = lam*sum(s*sum(R[a][b][e][f]*M[c][d][e][f] for e in R4 for f in R4) for (a, b, c, d), s in EPS)/2
    # left dual with upper indices: L^{ab}_{cd} = (1/2) eps^{abef} R_efcd ;  magnetic part H^a_c = L^{ab}_{cd} n_b n^d
    nu = [sum(gi[a][b]*n[b] for b in R4) for a in R4]
    H = [[Q(0)]*4 for _ in R4]; Dd = [[Q(0)]*4 for _ in R4]
    for (a, b, e, f), s in EPS:
        if n[b] == 0: continue
        for c in R4:
            H[a][c] += lam*s*n[b]*sum(R[e][f][c][d]*nu[d] for d in R4)/2
            for (g_, h, i, j), t in EPS:                                   # double dual D^{ac'} = (1/4) eps^{abef} eps^{c'dij} R_efij n_b n_d
                if g_ == c and n[h] != 0: Dd[a][c] += lam*lam*s*t*n[b]*n[h]*R[e][f][i][j]/4
    E = [[sum(R[a][b][c][d]*nu[b]*nu[d] for b in R4 for d in R4) for c in R4] for a in R4]
    n2 = sum(n[a]*nu[a] for a in R4)
    # D^{ac} H_ac, with H_ac = g_ae H^e_c; use the inverse of gi through E-type lowering: contract D^{ac} with g_ae H^e_c
    g = inverse(gi); Hl = [[sum(g[a][e]*H[e][c] for e in R4) for c in R4] for a in R4]
    DH = sum(Dd[a][c]*Hl[a][c] for a in R4 for c in R4)
    EH = sum(E[a][c]*sum(H[a][e]*gi[e][c] for e in R4) for a in R4 for c in R4)
    return P, DH, EH, n2
def random_form(seed, kappa, eps, spacelike, vorticity):
    rnd = random.Random(seed); q = lambda: Q(rnd.randint(-9, 9), rnd.randint(1, 4)); T = Ring((2,)*4, 2); T3 = Ring((3,)*4, 3)
    X = [T.var(i, 0) for i in R4]; eta = [-1, 1, 1, 1]
    con = 1 - (X[1]*X[1] + X[2]*X[2] + X[3]*X[3] - X[0]*X[0])*(Q(kappa)/2)          # 2-jet of (1 + kappa x.x/4)^(-2)
    size = Q(3, 4) if (eps > 0) == spacelike else Q(3, 5)      # 1 + 9/16 or 1 - 9/25 = det g/det f is a square
    first = [0, size, 0, 0] if spacelike else [size, 0, 0, 0]
    if vorticity:
        v = [S(T, {m: (first[a] if m == T.zero else q()) for m in T.mons}) for a in R4]
    else:                                                                           # v = N d(phi)
        phi = S(T3, {m: (first[m.index(1)] if sum(m) == 1 else q()) for m in T3.mons}); N = S(T, {m: (Q(1) if m == T.zero else q()) for m in T.mons})
        v = [N*S(T, {m: c for m, c in phi.d(a).c.items() if m in T.ok}) for a in R4]
    g = [[(con*eta[a] if a == b else T.const(0)) + v[a]*v[b]*eps for b in R4] for a in R4]
    R, gi = riemann(*jets(g, R4)); d = det([[g[a][b].at() for b in R4] for a in R4])
    return invariants(R, gi, [v[a].at() for a in R4], rational_sqrt(-d))
def kerr_point(r0, x0, M, a, Lam=0):
    T = Ring((2, 2), 2); g = kerr(T.var(0, r0), T.var(1, x0), M, a, Lam); R, gi = riemann(*jets(g, (2, 3)))
    return R, gi, (r0*r0 + a*a*x0*x0)/(1 + a*a*Q(Lam)/3)**2, (r0*r0 + a*a*x0*x0)
if __name__ == '__main__':
    rep = Report(); cases = []
    for kappa in (0, Q(3, 7)):
        for eps in (1, -1):
            for seed, sp in ((1, False), (2, True)):
                P, DH, EH, n2 = random_form(seed, kappa, eps, sp, False); cases.append((DH == 0, P != 0, (n2 > 0) == sp))
    rep.check('v free of vorticity: D.H = 0 in %d random cases (curvature of f 0 and 3/7, v timelike and spacelike, both signs eps)' % len(cases), all(c[0] and c[2] for c in cases))
    rep.check('in the same cases P is not 0: without a field equation for g the Pontryagin density need not vanish', all(c[1] for c in cases))
    rep.check('control, v with vorticity: D.H is not 0', all(random_form(s, 0, e, sp, True)[1] != 0 for s, e, sp in ((1, 1, False), (2, -1, True))))
    M = Q(1); ok = okl = okn = True; ratios = set()
    for r0, x0, a in ((Q(4), Q(1, 3), Q(3, 5)), (Q(3, 2), Q(-2, 5), Q(1)), (Q(-3), Q(5, 7), Q(7, 4)), (Q(1, 2), Q(1, 2), Q(4, 5))):
        R, gi, vol, S2 = kerr_point(r0, x0, M, a); ric = [[sum(gi[b][d]*R[a_][b][c][d] for b in R4 for d in R4) for c in R4] for a_ in R4]
        okl &= all(z == 0 for row in ric for z in row); q = a*x0
        formula = 96*M*M*r0*q*(3*r0*r0 - q*q)*(r0*r0 - 3*q*q)/S2**6
        for n in ([Q(1), Q(2), Q(-1), Q(1, 3)], [Q(1, 5), Q(1), Q(2), Q(3)]):
            P, DH, EH, n2 = invariants(R, gi, n, vol); ok &= abs(P) == abs(formula) != 0; ratios.add((P*n2*n2/EH, P*n2*n2/DH if n2 else 0, n2 > 0))
    rep.check('Kerr: Ricci tensor 0 at 4 points (a < M, a = M, a > M, r < 0, inside the horizon)', okl)
    rep.check('Kerr: |P| = 96 M^2 |r q (3 r^2 - q^2)(r^2 - 3 q^2)| / (r^2 + q^2)^6 with q = a x', ok)
    rep.check('Kerr, 8 normals, timelike and spacelike: P = c E.H/(n.n)^2 = c\' D.H/(n.n)^2 with constants %s' % sorted({(int(z[0]), int(z[1])) for z in ratios}), len({abs(z[0]) for z in ratios}) == 1 and len({abs(z[1]) for z in ratios}) == 1 and len({z[2] for z in ratios}) == 2)
    R, gi, vol, S2 = kerr_point(Q(4), Q(1, 3), M, Q(3, 5), Q(1, 20)); ric = [[sum(gi[b][d]*R[a_][b][c][d] for b in R4 for d in R4) for c in R4] for a_ in R4]
    g = inverse(gi); q = Q(1, 5); P = invariants(R, gi, [Q(1), Q(2), Q(-1), Q(1, 3)], vol)[0]
    rep.check('Kerr-de Sitter, Lambda = 1/20: Ric = Lambda g and the same formula for |P|', all(ric[a][b] == g[a][b]/20 for a in R4 for b in R4) and abs(P) == 96*4*q*(48 - q*q)*(16 - 3*q*q)/S2**6)
    rep.end()
