# Theorem 3 (open sets that meet the axis). Exact rational arithmetic. Coordinates (r, y), y = sin^2(theta); the axis is y = 0.
# f = -X (dt + dtau)^2 + dX^2/(4 beta^2 X) + dY^2/(4 Y) + Y (dphi + W dt + dpsi)^2, X = (beta zeta)^2, Y = rho^2, and f + eps v v = Kerr:
# d_phi is a rotation of f, d_t is W d_phi plus beta times a boost. The equations (a1), (a2), (a3) below are (14), (15), (16) in the paper.
import random
from series import Q, Ring, Report
T = Ring((2, 2), 4); U = Ring((9,), 9)
def H12(r, a, M, Zp, bn):
    """H_1 and H_2; Zp = Z/p, bn = beta/n"""
    R = r*r + a*a; return (3*r*r - a*a)*Zp - (r*r - a*a) + bn*R*R/M, 3*(r*r - a*a)*Zp - (r*r - 3*a*a)
def state(rnd):
    f = lambda: Q(rnd.randint(1, 9)*rnd.choice((1, -1)), rnd.randint(1, 6))
    return dict(M=f(), a=f(), r=f(), eps=rnd.choice((1, -1)), vt=abs(f()), V=f(), vr=f(), kap=f(), kap1=f(), X2=f(), Y3=f())
def residuals(s, dQ=0, dm=0, eq2=True):
    """Builds f and v near an axis point from arbitrary values v_t, V, v_r, kappa, kappa', with (a2) and (a3) solved for Q' and mu'
    (dQ, dm: errors put in on purpose), and returns what is left of the equations f + eps v v = Kerr, d(d tau) = 0, d(d psi) = 0."""
    M, a, r0, e = s['M'], s['a'], s['r'], s['eps']; r, y = T.var(0, r0), T.var(1, 0); R = r*r + a*a; S = R - y*(a*a); De = R - 2*M*r; G = 2*M*r/S; G0 = 2*M*r/R; h = De/R
    g, h0, R0, G1 = G0.at(), h.at(), R.at(), G0.d(0).at()
    p = -e*s['vt']*s['V']/a; W = (p - g)*a/R0; Z = e*s['vt']**2; E = e*h0**2*s['vr']**2; mu = 1 + (Z - E)/h0; k = s['kap']
    bn = 0; H1, H2 = H12(r0, a, M, Z/p, bn); bn = (H2/k - H1)*M/R0**2; Q1 = 2*mu*bn + dQ                          # (a2); beta/n = Q'/(2 mu)
    b2 = Q1**2/(4*mu); mu1 = mu*(mu - 1)*(k*(Q1/mu + G1) + 2*M*(r0**2 - 3*a*a)/R0**2)/(k*Z) + dm                   # (a3)
    x = r - r0; Qs = Z + h0 + x*Q1 + x*x*(Q1*mu1/(4*mu)); Zs = Qs - h; ms = mu + x*mu1; Es = Zs - (ms - 1)*h; ks = k + x*s['kap1']; ps = G0 + R*(W/a)
    vr0 = (Es*e/(h*h)).sqrt(); vr0 = vr0 if s['vr'] > 0 else -vr0; vy = r*h*vr0*(ks - 1)/2; dQs = Q1 + x*(Q1*mu1/(2*mu))
    X = Qs - y*(r*(ks*Es + ms*h)*(2*b2)/dQs) + y*y*s['X2']; Yb = R + y*(a*a*(G0 - ps*ps/Zs)) + y*y*s['Y3']            # Y = y Yb
    vt = ((G - 1 + X - y*Yb*(W*W))*e).sqrt(); vb = (-1*G*a - Yb*W)*e/vt                                          # v_phi = y vb
    A = (vt - y*vb*W)*e/X; B = -1*vb*e/Yb; A1 = A.d(1).at(); vr1 = ((A*vy).d(0).at() - A1*s['vr'])/A.at(); vr = vr0 + y*vr1       # dtau = A w, dpsi = B w
    N = 1 - (vt - y*vb*W)*(vt - y*vb*W)*e/X + y*vb*vb*e/Yb; Yy = Yb + y*Yb.d(1); zz = lambda i, j: X.d(i)*X.d(j)/(4*b2*X)
    pp = R + y*G*(a*a) - Yb - y*vb*vb*e; rr = S/De - zz(0, 0) - y*Yb.d(0)*Yb.d(0)/(4*Yb) - N*vr*vr*e
    ry = 0 - zz(0, 1) - Yb.d(0)*Yy/(4*Yb) - N*vr*vy*e; yy = S/(4*(1 - y)) - Yy*Yy/(4*Yb) - y*(zz(1, 1) + N*vy*vy*e)     # y g_yy
    a1 = mu*(3*a*a*p*p/Z + g*(r0**2 - 3*a*a)) - r0**2*k**2*E
    zero = [pp.at(), pp.at(0, 1), rr.at(), rr.at(1, 0), ry.at(), yy.at(), (A*vr).d(1).at() - (A*vy).d(0).at(), yy.at(0, 1) - a1/(4*mu)]
    return zero, (B*vr).d(1).at() - (B*vy).d(0).at(), rr.at(0, 1)
def no_vr(M, a, r0, q0, q1):
    """E = 0: what is left of the (rr) equation at first order, times R Delta"""
    r = T.var(0, r0); R = r*r + a*a; h = 1 - 2*M*r/R; b2 = q1*q1*h.at()/(4*q0); q2 = (4*b2 - q1*h.d(0).at())/(2*h.at())
    x = r - r0; Qs = q0 + x*q1; X1 = -1*Qs*r*(2*b2)/(q1 + x*q2); R = R.at(); De = R - 2*M*r0
    return R*De*(-a*a/De - r0**2/R - (2*q1*X1.d(0).at()/q0 - q1**2*X1.at()/q0**2)/(4*b2))
def equations(r, a, M, W, beta, n, Zv):
    """kappa from (a2), and left minus right side of (a1), of (a3) in the form (17)"""
    R = r*r + a*a; G = 2*M*r/R; h = 1 - G; p = G + W*R/a; H1, H2 = H12(r, a, M, Zv/p, beta/n); m = n*n; k = H2/H1
    return k, r*r*k*k*(Zv - (m - 1)*h), m*(3*a*a*p*p/Zv + G*(r*r - 3*a*a))
def C(r, a, M, W, beta, n, Zv):
    """the polynomial C(r, n, Z): (17), first equation, times Z H_2^2"""
    R = r*r + a*a; G = 2*M*r/R; h = 1 - G; p = G + W*R/a; H1, H2 = H12(r, a, M, Zv/p, beta/n)
    return r*r*(Zv - (n*n - 1)*h)*Zv*H2*H2 - n*n*H1*H1*(3*a*a*p*p + G*(r*r - 3*a*a)*Zv)
def at_infinity(M, a2, n0):
    """W = 0, beta = 1, n = r + n0 + n2/r^2 + n3/r^3 + n4/r^4 + ...: n_k from the first equation (17); what is left of the second one, times n(mu-1)/2,
    at the orders r^0, ..., r^-5. Series in u = 1/r."""
    u = U.var(0, 0); one = 1 + u*u*a2; G = 2*M*u/one; c = {}; q0 = None
    def lam(nb, qb):
        Zb = qb - u*u*(1 - G); m3 = 2*M*u*u*u
        return Zb, ((3 - u*u*a2)*Zb*one - m3*(1 - u*u*a2) + 2*u*u*one*one/nb)/(3*(1 - u*u*a2)*Zb*one - m3*(1 - 3*u*u*a2))
    def first(q0, c):
        nb = 1 + u*n0; qb = 1 + u*(2*n0) + u*u*q0
        for k, v in c.items():
            t = U.const(v)
            for _ in range(k + 1): t = t*u
            nb = nb + t; qb = qb + t*Q(2, 1 - k)
        Zb, l = lam(nb, qb); u4 = u*u*u*u
        return nb, l, Zb - (nb*nb - u*u)*(1 - G) - nb*nb*l*l*(3*a2*G*G*u4/Zb + G*(1 - 3*u*u*a2))
    p0, p1 = (first(z, c)[2].at(2) for z in (Q(0), Q(1))); q0 = -p0/(p1 - p0)
    for k in (2, 3, 4, 5, 6):
        p0, p1 = (first(q0, {**c, k: z})[2].at(k + 1) for z in (Q(0), Q(1))); c[k] = -p0/(p1 - p0)
    nb, l, rest = first(q0, c); br = 3 - u*u*a2 - 3*(1 - u*u*a2)*l; assert br.at(0) == br.at(1) == 0
    right = -1*nb*(nb*nb - u*u)*br/(2*one); n1 = {0: Q(1), **{k + 1: -k*v for k, v in c.items()}}                          # right = u^2 * (n' according to (17))
    return [n1.get(j, Q(0)) - right.at(j + 2) for j in range(6)], all(rest.at(j) == 0 for j in range(8))
if __name__ == '__main__':
    rep = Report(); rnd = random.Random(5); good = bad2 = bad3 = done = 0; signs = set()
    while done < 40:
        s = state(rnd)
        try: z, c2, c3 = residuals(s); _, d2, _ = residuals(s, dQ=Q(1, 7)); _, e2, e3 = residuals(s, dm=Q(1, 7))
        except ZeroDivisionError: continue
        done += 1; good += not any(z) and c2 == 0 and c3 == 0; bad2 += d2 != 0; bad3 += e2 == 0 and e3 != 0
    rep.check('the three equations on the axis, 40 random states: with (a2) and (a3) every equation up to first order holds, except (yy), which leaves (a1)', good == 40)
    rep.check('control: with a wrong Q\' the form d psi is not closed, with a wrong mu\' the (rr) equation fails (40 states each)', bad2 == bad3 == 40)
    rep.check('v_r = 0 on the axis: the (rr) equation leaves M r (r^2 - 3 a^2)', all(no_vr(M, a, r, q0, q1) == M*r*(r*r - 3*a*a) for M, a, r, q0, q1 in ((Q(1), Q(3, 5), Q(4), Q(2), Q(1, 3)), (Q(2), Q(-7, 4), Q(1, 2), Q(5), Q(-2)))))
    ks = [equations(r, a, M, Q(0), Q(0), Q(1), 2*M*r/(r*r + a*a)) for r in (Q(3), Q(-5, 2)) for a, M in ((Q(3, 5), Q(1)), (Q(7, 4), Q(1)))]
    rep.check('control: the Kerr-Schild form (beta = 0, W = 0, mu = 1, Z = G) satisfies all three equations, with kappa = 1', all(k == 1 and l == m for k, l, m in ks))
    b = Q(10**9); near = lambda x, t: abs(x/t - 1) < Q(1, 10**5); ok = True
    for a, M, be, z0 in ((Q(3, 5), Q(1), Q(2), Q(1, 3)), (Q(7, 4), Q(2), Q(-1, 5), Q(0))):
        G = 2*M*b/(b*b + a*a); k, l, m = equations(b, a, M, Q(0), be, Q(1), 2*be*b + z0 + G); ok &= near(k, Q(3, 4)) and near(l, Q(9, 8)*be*b**3) and abs(m) < 9*b*(1 + M)
        for W in (Q(1, 3), Q(-2)): k, l, m = equations(b, a, M, W, be, Q(1), 2*be*b + z0 + G); ok &= near(k, -M/(be*b*b)) and near(l, 2*M*M/(be*b)) and near(m, 3*W*W*b**3/(2*be))
    rep.check('v null on the axis (mu = 1), r = 10^9: kappa and the two sides of (a1) have the leading terms of the paper', ok)
    ok = True
    for r, a, M, be in ((Q(3), Q(3, 5), Q(1), Q(2)), (Q(-5, 2), Q(7, 4), Q(2), Q(-1, 5))):
        n = 3*be*(r*r + a*a)**2*(r*r - a*a)/(4*a*a*M*r*r); ok &= H12(r, a, M, (r*r - 3*a*a)/(3*(r*r - a*a)), be/n) == (0, 0)
    rep.check('H_1 = H_2 = 0 gives Z/p and n of the paper', ok)
    ok = True
    for i in range(20):
        r, a, M, W, be, n, Zv = (Q(rnd.randint(1, 30), rnd.randint(1, 7)) for _ in range(7)); R = r*r + a*a; p = 2*M*r/R + W*R/a; k = equations(r, a, M, W, be, n, Zv)[0]
        a3 = ((2*be/n + 2*M*(a*a - r*r)/R**2) + 2*M*(r*r - 3*a*a)/(R*R*k))/Zv; ok &= a3 == -2*M/(R*R*p)*(3*r*r - a*a - 3*(r*r - a*a)/k)
    rep.check('the second equation (17) follows from (a2) and (a3), 20 random points', ok)
    b = Q(10**18); ok = True; a, M, be, W = Q(3, 5), Q(2), Q(1, 2), Q(3, 7)
    for n in (Q(2), Q(-5, 3)):
        for t in (Q(1), Q(-2), Q(1, 3)):
            ok &= abs(C(b, a, M, W, be, n, t*10**45)/b**12 - (9*a*a*t**4/W**2 - 3*W*W*be*be/M**2)) < Q(1, 10**4)
            ok &= abs(C(b, a, M, Q(0), be, n, t*10**6)/(b**9*10**6) - (9*t**4/(4*M*M) - 2*be*be*t/M)) < Q(1, 10**4) and abs(C(b, a, M, Q(0), be, n, t/b**3)/b**6 + be*be*(12*a*a + 2*t/M)) < Q(1, 10**4)
    rep.check('the polynomial C for large r: four roots of order r^(5/2) for W not 0; three of order r^(1/3) and one -6 a^2 M/r^3 for W = 0', ok)
    x = [at_infinity(M, a2, n0) for M, a2, n0 in ((Q(1), Q(2, 5), Q(0)), (Q(3), Q(9, 4), Q(1, 2)))]
    rep.check('W = 0, n = r + n0 + ...: order r^-3 leaves (M/3)(16 - 11 a^2) (unit beta = 1)', all(q and t[:3] == [0, 0, 0] and t[3] == M*(16 - 11*a2)/3 for (t, q), M, a2 in zip(x, (1, 3), (Q(2, 5), Q(9, 4)))))
    a2 = Q(16, 11); rep.check('a^2 = 16/11: order r^-4 leaves -20 M n0', all(at_infinity(M, a2, n0)[0][:5] == [0, 0, 0, 0, -20*M*n0] for M, n0 in ((Q(1), Q(1, 3)), (Q(5, 2), Q(-2)))))
    rep.check('a^2 = 16/11, n0 = 0: order r^-5 leaves -(1644/121) M, which is not 0', all(at_infinity(M, a2, Q(0))[0] == [0]*5 + [Q(-1644, 121)*M] for M in (Q(1), Q(7, 3))))
    rep.end()
