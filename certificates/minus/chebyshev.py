"""Even functions of y on [0,1] as Chebyshev series in x. Map: s=y^2=EPS t/q, q=1+EPS-t, t=(1+x)/2.
Y=y d/dy = al(x) d/dx ; d/ds = be(x) d/dx. al is a quadratic polynomial, |al|<=1+EPS on [-1,1]."""

from shooting import *

_p = ctx.prec
ctx.prec = 1400
EPS = arb("0.08")
ctx.prec = _p  # built at high precision, not at the import default of 53 bits
pi = lambda: arb.pi()


def geom(x):
    t = (1 + x) / 2
    q = 1 + EPS - t
    s = EPS * t / q
    return (
        s,
        4 * t * q / (1 + EPS),
        2 * (1 + EPS - 2 * t) / (1 + EPS),
        2 * q * q / (EPS * (1 + EPS)),
        -2 * q / (EPS * (1 + EPS)),
    )  # s, al, al', be, be'


class Grid:
    def __init__(g, m):
        g.m = m
        P = arb.pi()
        g.cs = [(P * j / m).cos() for j in range(2 * m)]
        g.x = g.cs[: m + 1]
        h = arb("0.5")
        g.V2C = arb_mat(
            [
                [
                    g.cs[(j * k) % (2 * m)] * (h if j in (0, m) else 1) * 2 / m * (h if k in (0, m) else 1)
                    for j in range(m + 1)
                ]
                for k in range(m + 1)
            ]
        )
        g.C2V = arb_mat([[g.cs[(j * k) % (2 * m)] for k in range(m + 1)] for j in range(m + 1)])
        G = [geom(x) for x in g.x]
        g.s = [a[0] for a in G]
        g.s[m] = arb(0)
        g.y = [a.sqrt() for a in g.s]
        D = g.dmat()
        g.Dv = g.C2V * D * g.V2C
        D2 = g.C2V * D * D * g.V2C
        g.Y = arb_mat([[(G[i][1] * g.Dv[i, j]).mid() for j in range(m + 1)] for i in range(m + 1)])
        g.L = arb_mat(
            [
                [
                    (
                        4 * g.s[i] * (G[i][3] ** 2 * D2[i, j] + G[i][3] * G[i][4] * g.Dv[i, j])
                        + 10 * G[i][3] * g.Dv[i, j]
                    ).mid()
                    for j in range(m + 1)
                ]
                for i in range(m + 1)
            ]
        )

    def dmat(g):
        m = g.m
        M = [[arb(0)] * (m + 1) for _ in range(m + 1)]
        for n in range(m + 1):
            for k in range(n - 1, -1, -2):
                M[k][n] = arb(2 * n if k else n)
        return arb_mat(M)


def col(v):
    return arb_mat([[t] for t in v])


def chder(c):
    n = len(c) - 1
    d = [arb(0)] * (n + 3)
    for k in range(n, 0, -1):
        d[k - 1] = d[k + 1] + 2 * k * c[k]
    d[0] = d[0] / 2
    return d[: max(n, 1)]


def chval(c, x):
    b1 = x * 0
    b2 = x * 0
    for k in range(len(c) - 1, 0, -1):
        b1, b2 = 2 * x * b1 - b2 + c[k], b1
    return x * b1 - b2 + c[0]


def step_poly(g, ps, q, K):
    """Taylor coefficients in tau of the collocated system psi'=q-psi-Y psi, q'=-2q-Yq+Lap psi+N(psi). Rounded: only an approximation."""
    m = g.m
    P = [ps]
    Q = [q]
    y = g.y
    S = [[(2 * y[i] * ps[i]).sin()] for i in range(m + 1)]
    Cn = [[(2 * y[i] * ps[i]).cos()] for i in range(m + 1)]
    for k in range(K):
        p = P[k]
        qq = Q[k]
        Yp = (g.Y * col(p)).entries()
        YQ = (g.Y * col(qq)).entries()
        Ap = (g.L * col(p)).entries()
        F = [
            (2 * y[i] * p[i] - S[i][k]) / y[i] ** 3
            if i < m
            else arb(4)
            / 3
            * sum(
                (P[u][m] * P[v][m] * P[k - u - v][m] for u in range(k + 1) for v in range(k - u + 1)), arb(0)
            )
            for i in range(m + 1)
        ]
        P.append([((qq[i] - p[i] - Yp[i]) / (k + 1)).mid() for i in range(m + 1)])
        Q.append([((-2 * qq[i] - YQ[i] + Ap[i] + F[i]) / (k + 1)).mid() for i in range(m + 1)])
        n = k + 1
        for i in range(m + 1):
            u = 2 * y[i] / n
            a = arb(0)
            b = arb(0)
            for j in range(1, n + 1):
                t = j * P[j][i]
                a += t * Cn[i][n - j]
                b += t * S[i][n - j]
            S[i].append((a * u).mid())
            Cn[i].append((-b * u).mid())
    return P, Q


_p = ctx.prec
ctx.prec = 1400
RHO = arb("1.2")
ctx.prec = _p


def supbounds(mx, E, K):
    """f analytic in the closed ellipse of parameter RHO, |f|<=E there, |f|<=mx at the K first-kind Chebyshev nodes.
    Returns bounds on [-1,1] for |f| and |f'|: interpolant (Lebesgue constant, Markov) + truncation+aliasing 2 sum_{k>=K}|c_k|, |c_k|<=2E RHO^-k."""
    La = 2 / arb.pi() * arb(K).log() + 1
    q = 1 / RHO
    need(mx >= 0 and E >= 0, "supbounds input")
    s0 = q**K / (1 - q)
    s2 = q**K * (K * K / (1 - q) + 2 * K * q / (1 - q) ** 2 + q * (1 + q) / (1 - q) ** 3)
    return up(La * mx + 4 * E * s0), up(arb(K) ** 2 * La * mx + 4 * E * s2)


def nodesT(K, m):  # first-kind nodes with T_0..T_m as cos(k phi): no recurrence, no interval growth
    P = arb.pi()
    for j in range(K):
        ph = P * (2 * j + 1) / (2 * K)
        yield ph.cos(), [(ph * k).cos() for k in range(m + 1)]


def Tat(x, m):
    ph = x.acos()
    return [(ph * k).cos() for k in range(m + 1)]


def ellipse_box(j, nb, m):
    """T_0..T_m on the j-th of nb closed arcs of the ellipse z=(RHO e^{i a}+RHO^-1 e^{-i a})/2."""
    P = arb.pi()
    a = P * (2 * j + 1) / nb
    a = arb(a.mid(), up(P / nb) + up(arb(a.rad())))
    Z = []
    for k in range(m + 1):
        c, s = (a * k).cos(), (a * k).sin()
        u = RHO**k
        v = 1 / u
        Z.append(acb((u + v) * c / 2, (u - v) * s / 2))
    return Z


def matvals(C, T):
    if isinstance(T[0], acb):
        R = C * arb_mat([[t.real, t.imag] for t in T])
        return [acb(R[i, 0], R[i, 1]) for i in range(C.nrows())]
    R = C * col(T)
    return [R[i, 0] for i in range(C.nrows())]


def csqrt(s):
    return s.sqrt() if (not isinstance(s, acb) or bool(s.real > 0)) else (-s).sqrt() * acb(0, 1)


def coefrows(g, vecs):  # rows of Chebyshev coefficients of p, p', p''
    C = g.V2C * arb_mat([[v[j] for v in vecs] for j in range(g.m + 1)])
    D = g.dmat()
    C1 = D * C
    return C.transpose(), C1.transpose(), (D * C1).transpose()


def digest(o):  # of the numerical content only
    import hashlib, json

    return hashlib.sha256(
        json.dumps({k: v for k, v in o.items() if k not in ("sha256", "upstream")}, sort_keys=True).encode()
    ).hexdigest()
