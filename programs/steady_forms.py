# Theorem 2 and Proposition 8. Exact rational arithmetic. Coordinates (r, y), y = sin^2(theta).
# Steady, axisymmetric strict form g = f + eps v v with d_phi = k (rotation of f), d_t = W d_phi + (translation xi of f), f(xi, xi) = -c2.
# Necessary condition: dI ^ dq = 0 for the two rational functions q and I below.
import random
from series import Q, Ring, S, Report
T = Ring((3, 3), 3)
def bl(r0, y0, M, a):
    r, y = T.var(0, r0), T.var(1, y0); s = r*r + a*a*(1 - y); De = r*r - 2*M*r + a*a
    return -(1 - 2*M*r/s), -2*M*r*y*a/s, ((r*r + a*a)*(r*r + a*a) - De*y*(a*a))*y/s, (De/s, T.const(0), 4*y*(1 - y)/s)
def parts(m, c2, W, k2):
    tt, tp, pp, (irr, iry, iyy) = m; ip = lambda u, v: irr*u.d(0)*v.d(0) + iry*(u.d(0)*v.d(1) + u.d(1)*v.d(0)) + iyy*u.d(1)*v.d(1)
    D = tt - 2*W*tp + W*W*pp + c2; e = tp - W*pp; Y = pp - e*e/D; q = Y*D/e
    return ip, D, e, Y, q
def test(m, c2, W, k2=Q(1)):
    """dI ^ dq, L = d(ln I)/dy at fixed q, I"""
    ip, D, e, Y, q = parts(m, c2, W, k2); J = q*m[2]/e - q*q/c2                       # J = Y + (Y^2 D/e^2)(1 - D/c2)
    I = J*(ip(q, q) + ip(Y, q)*ip(Y, q)/(4*k2*Y - ip(Y, Y))); w = I.d(0).at()*q.d(1).at() - I.d(1).at()*q.d(0).at()
    return w, (I.d(1).at() - I.d(0).at()*q.d(1).at()/q.d(0).at())/I.at(), I.at(), J.at() - (Y + Y*Y*D*(1 - D/c2)/(e*e)).at()
def null_translation(m, W, k2):
    ip, D, e, Y, q = parts(m, Q(0), W, k2); X = ip(Y, q); return (ip(q, q)*(4*k2*Y - ip(Y, Y)) + X*X).at()
def manufactured(x0, z0, c2, W, k2, eps):
    """f = -c2 (dt + ..)^2 + k2 x^2 (dphi + W dt + ..)^2 + dx^2 + dz^2 and a rotational v with free functions; then I = 1/F(q)^2."""
    x, z = T.var(0, x0), T.var(1, z0); q = 3 + x*x + 2*z + x*z*z/5; p = 1 + z/3 + x*x/11; F = 1 + q*q/7; Y = x*x*k2
    vp = p*Y; de = q*p*eps; vt = de + W*vp; w = [F*q.d(i)/p for i in (0, 1)]             # q = eps*delta*Y/v_phi, w = F Y dq/v_phi
    n = eps + Y*p*p - de*de/c2; g = [[(1 if i == j else 0) + n*w[i]*w[j] for j in (0, 1)] for i in (0, 1)]; det = g[0][0]*g[1][1] - g[0][1]*g[0][1]
    return (Y*W*W - c2 + vt*vt*eps, Y*W + vt*vp*eps, Y + vp*vp*eps, (g[1][1]/det, -g[0][1]/det, g[0][0]/det)), 1/F.at()**2
def second_order(M, tau, lam, x0, w1):
    """tau^2 = 2M/r at the point, c2 = lam^2; tau, lam, sqrt(lam^2 - 1 + tau^2), sqrt(1 - x0^2) rational. Residuals of the (r, x) equations at order a^2."""
    Z = Ring((2, 3, 3), 3, (1, 2)); c2 = lam**2; K = c2 - 1; r0 = 2*M/tau**2
    a, r, x = Z.var(0, 0), Z.var(1, r0), Z.var(2, x0); y = 1 - x*x; s = r*r + a*a*x*x; De = r*r - 2*M*r + a*a; R2 = r*r + a*a; W = a*w1
    tt = 2*M*r/s - 1; tp = -2*M*r*y*a/s; pp = (R2*R2 - De*y*a*a)*y/s
    D = tt - 2*W*tp + W*W*pp + c2; e = tp - W*pp; Y = pp - e*e/D; rho = Y.sqrt(); N = 1 + e*e/(D*Y) - D/c2; de = D.sqrt()
    g = 2*M/r; u = g + w1*r*r; H = g - u*u/(K + g); d0 = (K + g).sqrt(); w0 = (g*c2).sqrt()/(1 - g); A = d0*(g*c2).sqrt()/g
    z = r*x - a*a*H*x*x*x/(2*r); h2 = A*x*x*(H/r + H.d(1)/2)/2; wr = (d0*w0 + a*a*h2.d(1))/de; wx = a*a*h2.d(2)/de
    res = (s/(1 - x*x) - rho.d(2)*rho.d(2) - z.d(2)*z.d(2) - N*wx*wx, -1*rho.d(1)*rho.d(2) - z.d(1)*z.d(2) - N*wr*wx, s/De - rho.d(1)*rho.d(1) - z.d(1)*z.d(1) - N*wr*wr)
    E = (r*r/A)*(A*(H/r + H.d(1)/2)).d(1) - (g/(1 - g) - 2*H + 2*r*H.d(1) - g*(g + u*u - g*g - c2*u*u/(K + g))/(1 - g)/(1 - g) - g*(g + u*u - g*g)/(1 - g)/(K + g))
    P = Ring((1, 2), 2)              # orders a^0 and a^1 must vanish as well; what is returned is the coefficient of a^2, up to order (1, 2) in (r, x)
    assert all(t.at(n, i, j) == 0 for t in res for n in (0, 1) for i in (0, 1) for j in range(2 - i))
    return [S(P, {(i, j): t.at(2, i, j) for i, j in P.mons if i + j < 2}) for t in res] + [r0, E.at()]
def rest_ratio(M, K, w1, r0):
    """E/H at r0; A enters only through r A'/A = K/(2 (K + g))"""
    r = T.var(0, r0); g = 2*M/r; u = g + w1*r*r; D0 = K + g; H = g - u*u/D0; P = H + r*H.d(0)/2; c2 = 1 + K
    E = P*K/(2*D0) + r*P.d(0) - P - (g/(1 - g) - 2*H + 2*r*H.d(0) - g*(g + u*u - g*g - c2*u*u/D0)/(1 - g)/(1 - g) - g*(g + u*u - g*g)/(1 - g)/D0)
    return E.at()/H.at()
if __name__ == '__main__':
    rep = Report(); M = Q(1); rnd = random.Random(3); big = Q(10**9)
    pts = ((Q(3), Q(1, 3)), (Q(7, 5), Q(2, 7)), (Q(-4), Q(4, 5)))
    rep.check('control: Kerr-Schild parameters c2 = 1, W = 0, k = 1 give dI^dq = 0 (a < M, a = M, a > M)', all(test(bl(*p, M, a), Q(1), Q(0))[0] == 0 for p in pts for a in (Q(3, 5), Q(1), Q(7, 4))))
    rep.check('Kerr-Schild parameters: I = (r^2 + a^2)^2 Delta^2/(M^2 a^4), a function of q = -(r^2 + a^2)/a', all(test(bl(r, y, M, a), Q(1), Q(0))[2] == (r*r + a*a)**2*(r*r - 2*M*r + a*a)**2/(M*M*a**4) for r, y in pts for a in (Q(3, 5), Q(7, 4))))
    ok = True
    for c2, W, k2, eps in ((Q(2), Q(1, 3), Q(1), 1), (Q(1, 2), Q(0), Q(1), -1), (Q(-3), Q(2), Q(4), 1)):
        g, ref = manufactured(Q(3, 2), Q(1, 4), c2, W, k2, eps); t = test(g, c2, W, k2); ok &= t[0] == 0 and t[2] == ref and t[3] == 0
    rep.check('control: three metrics that have such a form give dI^dq = 0 and I = 1/F^2', ok)
    g, ref = manufactured(Q(3, 2), Q(1, 4), Q(2), Q(1, 3), Q(1), 1)
    rep.check('control: the same metric with a wrong W, c2 or k gives dI^dq not 0', all(test(g, *z)[0] != 0 for z in ((Q(2), Q(1, 2), Q(1)), (Q(3), Q(1, 3), Q(1)), (Q(2), Q(1, 3), Q(2)))))
    n = 0; ok = True
    while n < 40:
        a = rnd.choice([Q(1, 3), Q(4, 5), Q(1), Q(7, 4), Q(-2, 3)]); c2 = rnd.choice([Q(1), Q(2), Q(-1), Q(1, 2), Q(9, 7)]); W = rnd.choice([Q(0), Q(1, 3), Q(-2), Q(1, 50)]); k2 = rnd.choice([Q(1), Q(1), Q(4), Q(1, 9)])
        if (c2, W, k2) == (1, 0, 1): continue
        ok &= test(bl(rnd.choice([Q(1, 2), Q(3, 2), Q(5, 2), Q(6), Q(-3)]), Q(rnd.randint(1, 9), 10), M, a), c2, W, k2)[0] != 0; n += 1
    rep.check('Kerr, 40 random points and parameters: dI^dq is not 0', ok)
    def lead(target, cases): return all(abs(test(bl(big, y, M, a), c2, W, k2)[1]*big**2/a**2 - target) < Q(1, 10**5) for c2, W, k2 in cases for y, a in ((Q(1, 5), Q(1)), (Q(3, 4), Q(3, 5))))
    rep.check('Kerr, r = 10^9, W = 0, k = 1, c2 not 1: L r^2/a^2 = -5/3', lead(Q(-5, 3), [(c, Q(0), Q(1)) for c in (Q(3), Q(-2), Q(1, 5))]))
    rep.check('Kerr, r = 10^9, W not 0, any c2 and k: L r^2/a^2 = 3', lead(Q(3), [(Q(1), Q(2, 7), Q(1)), (Q(1), Q(-3), Q(4)), (Q(5), Q(1, 9), Q(1)), (Q(-1), Q(4), Q(1, 4))]))
    rep.check('Kerr, r = 10^9, W = 0, k not 1: L = 1/(k^2 - 1 + y)', all(abs(test(bl(big, Q(3, 4), M, Q(1)), c2, Q(0), k2)[1] - 1/(k2 - Q(1, 4))) < Q(1, 10**5) for c2, k2 in ((Q(1), Q(4)), (Q(3), Q(1, 9)))))
    y = Q(1, 3); a = Q(3, 5)
    rep.check('lightlike translation, leading terms at r = 10^9: 36 r^6 y (k^2 - 1 + y) for W = 0 and -16 M^2 k^2/(W^2 r^4) for W not 0',
              all(abs(null_translation(bl(big, y, M, a), Q(0), k2)*(2*M*a)**2/(36*big**6*y*(k2 - 1 + y)) - 1) < Q(1, 10**5) for k2 in (Q(1), Q(4))) and
              all(abs(null_translation(bl(big, y, M, a), W, k2)*W**2/(-16*M*M*k2/(W*W*big**4)) - 1) < Q(1, 10**5) for W, k2 in ((Q(1, 3), Q(1)), (Q(-2), Q(4)))))
    # near null: c2 = 1 + K, W = w K^2, a = 3M/5, k = 1
    K = Q(1, 10**15); L = lambda p, w: test(bl(*p, M, a), 1 + K, w*K*K)[1]/K**2; L1 = lambda p: test(bl(*p, M, a), 1 + K, Q(0))[1]/K; need = []
    rep.check('near null, a = 3M/5: with W = K the coefficient of K in L is not 0, so W is O(K^2)', all(abs(test(bl(*p, M, a), 1 + K, K)[1]/K) > Q(1, 10**6) for p in ((Q(4), Q(1, 3)), (Q(9), Q(3, 4)))))
    P4 = ((Q(4), Q(1, 3)), (Q(9), Q(3, 4)), (Q(3), Q(1, 2)))
    for p in P4: b = L(p, Q(0)); need.append(float(-b/(L(p, Q(1)) - b)))
    rep.check('near null, a = 3M/5: L/K -> 0, and L/K^2 vanishes at three points only for three different constants w = %s' % ['%.3f' % z for z in need], all(abs(L1(p)) < Q(1, 10**9) for p in P4) and len({round(z, 3) for z in need}) == 3)
    # slow rotation: series in a up to a^2 around the Gordon form of Schwarzschild with c2 = 1 + K. Variables (a, r, x), y = 1 - x^2, W = w1 a.
    ok = okf = okw = True
    for tau, lam, x0 in ((Q(9, 16), Q(5, 4), Q(3, 5)), (Q(5, 9), Q(5, 3), Q(5, 13)), (Q(3, 4), Q(4, 5), Q(-3, 5)), (Q(1, 2), Q(1), Q(4, 5))):
        for w1 in (Q(0), Q(1, 7), Q(-2)):
            K, g0 = lam**2 - 1, tau**2; xx, rx, rr, r0, E = second_order(M, tau, lam, x0, w1); ok &= not xx.c and not rx.c
            coef = rr.d(1).at()/(2*x0); okf &= coef == -E/r0**2
            if w1 == 0: okf &= coef == -3*K**2*g0*(3*K + 2*g0)/(4*(K + g0)**3*r0**2)
            if (K, w1) != (0, 0): okw &= coef != 0
    rep.check('slow rotation, order a^2: two of the three equations are solved by z_2 and h_2 of the paper (12 cases)', ok)
    rep.check('slow rotation, order a^2: the third one leaves -(E/r^2) x^2 with E of the paper, and E = 3 K^2 g (3K + 2g)/(4 (K + g)^3) for W = 0', okf)
    rep.check('slow rotation, order a^2: this rest is not 0 in all sampled cases with (K, w1) not (0, 0)', okw)
    # E is a rational function of r. Its leading term for w1 not 0: (9/2) H if K is not 0, 6 H if K = 0
    rep.check('slow rotation, W not 0: E/H -> 9/2 (K not 0) and 6 (K = 0) at r = 10^9', all(abs(rest_ratio(M, K, w1, big) - t) < Q(1, 10**5) for K, w1, t in ((Q(2), Q(1, 7), Q(9, 2)), (Q(-1, 3), Q(-2), Q(9, 2)), (Q(0), Q(3), Q(6)))))
    rep.end()
