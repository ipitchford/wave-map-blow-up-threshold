"""A posteriori validation in a separate similarity frame."""

from spec import (
    arb,
    acb,
    ctx,
    arb_mat,
    arb_series,
    need,
    up,
    hi,
    lo_,
    ball,
    horner,
    chder,
    chval,
    Grid,
    geom,
    nodesT,
    ellipse_box,
    step_poly,
    col,
)
from bounds import interpolate, derivatives, row, ceilings
from manifold import departure

e = arb(3) / 4


def geometry(x):
    return geom(x, e)


def say(*a):
    print(*a, flush=True)


def l1(c):
    return up(sum(map(up, c), arb(0)))


def add(*cs):
    return [
        sum((c[k] for c in cs if k < len(c)), arb(0)) for k in range(max(map(len, cs)))
    ]


def scale(a, c):
    return [a * t for t in c]


def Y(c, eps=e):
    # alpha = 2(1+x)(eps+1-(1+x)/2)/(1+eps)
    A = [2 * (eps + arb(1) / 4) / (1 + eps), 2 * eps / (1 + eps), -1 / (2 * (1 + eps))]
    d = chder(c)
    r = [arb(0)] * (len(d) + 2)
    for i, a in enumerate(A):
        for j, b in enumerate(d):
            r[i + j] += a * b / 2
            r[abs(i - j)] += a * b / 2
    return r


def jet(x):
    # x derivatives -> ordinary y derivatives on the trial ball
    b = 2 * (1 + e) / e
    db = 2 / e
    ddb = 1 / (e * (1 + e))
    f = b * x[1]
    g = b**2 * x[2] + b * db * x[1]
    a = [x[0], 2 * f, 2 * f + 4 * g]
    if len(x) > 3:
        k = b**3 * x[3] + 3 * b * b * db * x[2] + (b * db**2 + b * b * ddb) * x[1]
        a.append(12 * g + 8 * k)
    return a


def jump(f, q):
    a, b, c, d = jet(f)
    u, v, w = jet(q)
    return [
        up(t)
        for t in (
            a + b,
            3 * b + c + u + v,
            3 * a + 5 * b + c + 3 * u + v,
            8 * b + 7 * c + d + 3 * u + 5 * v + w,
        )
    ]


def raw(c, n):
    a = [l1(c)]
    for _ in range(n):
        c = chder(c)
        a.append(l1(c))
    return a


def ellnorm(c, R):
    return up(sum((up(z) * R**i for i, z in enumerate(c)), arb(0)))


def induced(f, ft, eps=e):
    return add(ft, f, Y(f, eps))


def pullback(a, at, L, old):
    return scale(L, a), scale(L**2, induced(a, at, old))


def first(g, L, side):
    ctx.prec = 550
    a, at = departure(side)
    ctx.prec = 550
    old = arb("0.08")
    u, v = pullback(a, at, L, old)

    def X(x):
        t = (1 + x) / 2
        return 2 * (1 + old) * e * L**2 * t / (old * (1 + e - t) + e * L**2 * t) - 1

    ps, q = [[chval([t.mid() for t in c], X(x)).mid() for x in g.x] for c in (u, v)]
    # Define an intermediate pair of polynomials. Check its discrepancy separately.
    init = tuple([[a.mid() for a in (g.V2C * col(b)).entries()] for b in (ps, q)])
    K = 370
    R = arb("1.5")
    A = (R + 1 / R) / 2
    need(old * (1 + e) > up(e * L**2 - old) * (1 + A) / 2, "pullback pole")
    mx = [arb(0)] * 2
    for x, _ in nodesT(K, 0):
        for i, c in enumerate((u, v)):
            mx[i] = mx[i].max(
                up(chval([t.mid() for t in c], X(x)) - chval(init[i], x))
                + l1([t.rad() for t in c])
            )
    w = arb(1)
    for j in range(512):
        z = X(ellipse_box(j, 512, 1, R)[1])
        d = (z * z - 1).sqrt()
        w = w.max(up(z + d)).max(up(z - d))
    bd = []
    for i, c in enumerate((u, v)):
        E = ellnorm(c, w) + ellnorm(init[i], R)
        bd.append(interpolate(mx[i], E, K, R, 3 - i))
    say("pullback ordinary jet costs", row(jet(bd[0])), row(jet(bd[1])))
    if L > arb(".147305") and side == 1:
        ceilings(jet(bd[0])+jet(bd[1]), "2.8e-35 3.57e-29 4.56e-23 5.83e-17 1.18e-33 1.50e-27 1.92e-21",
                 "projection jet report")
    return init, jump(*bd)


def sinc(z):
    if abs(z) > arb("0.3"):
        return z.sin() / z
    q = up(z) ** 2 / 6
    need(q < 1, "sinc range")
    return arb(1) - arb(0, up(q))


def potential_bound(y, a, u):
    V = 4 * a * a * sinc(y * a) ** 2
    W = 8 * a * u * sinc(2 * y * a)
    return hi(W - V).max(hi(3 * V - W))


def residual_coefficient(n, p, d, dd, s, al, da, be, db):
    return (
        (n + 2) * (n + 1) * p[n + 2]
        + (n + 1) * (3 * p[n + 1] + 2 * al * d[n + 1])
        + (al * al - 4 * s * be * be) * dd
        + (al * da + 3 * al - 4 * s * be * db - 10 * be) * d[n]
        + 2 * p[n]
    )


class Mesh:
    def __init__(self, m):
        self.g = Grid(m, e)
        self.D = self.g.dmat()
        self.N = 250
        T = list(nodesT(self.N, m))
        self.NM = arb_mat([t for _, t in T]).transpose()
        self.gm = [geometry(x) for x, _ in T]
        self.count = 540
        ar = []
        self.r = []
        for j in range(self.count):
            ph = arb.pi() * (2 * j + 1 + ball(arb(1))) / (2 * self.count)
            ar.append([(ph * k).cos() for k in range(m + 1)])
            s = geometry(ar[-1][1])[0]
            self.r.append(s.sqrt() if s > 0 else ball(up(s).sqrt()))
        self.tm = arb_mat(ar)

    def polynomial(self, old, h, K):
        g = self.g
        ps, q = [[chval(c, x).mid() for x in g.x] for c in old]
        P, _ = step_poly(g, ps, q, K)
        cf = [[a.mid() for a in (g.V2C * col(b)).entries()] for b in P]
        start = cf[0], induced(cf[0], cf[1])
        j = jump(
            *[
                raw(add(u, scale(-1, v)), 3 - i)
                for i, (u, v) in enumerate(zip(start, old))
            ]
        )
        f = [horner(list(v), h) for v in zip(*cf)]
        ft = [horner([k * v[k] for k in range(1, K + 1)], h) for v in zip(*cf)]
        return cf, j, (f, induced(f, ft))

    def defects(self, cf, h):
        # All times. Nodes: power series in time plus complex circle. Ellipse: triangle bound.
        K = len(cf) - 1
        M = 80
        ctx.cap = M + 1
        need(2 <= K <= M and h > 0, "step degrees")
        hp = [h**k for k in range(K + 1)]
        C = arb_mat(cf)
        Cd = (self.D * C.transpose()).transpose()
        Cdd = (self.D * Cd.transpose()).transpose()
        A, B, D = [U * self.NM for U in (C, Cd, Cdd)]
        mx = arb(0)
        for i, (s, al, da, be, db) in enumerate(self.gm):
            y = s.sqrt()
            y3 = 1 / y**3
            p = [A[k, i] for k in range(K + 1)] + [arb(0)] * 2
            d = [B[k, i] for k in range(K + 1)] + [arb(0)]
            S = arb_series([2 * y * p[k] * hp[k] for k in range(K + 1)], M + 1).sin()
            val = arb(0)
            for n in range(K + 1):
                rr = residual_coefficient(n, p, d, D[n, i], s, al, da, be, db)
                val += up((rr - 2 * p[n] / s) * hp[n] + S[n] * y3)
            for n in range(K + 1, M + 1):
                val += up(S[n] * y3)
            mx = mx.max(up(val))
        P = up(sum((l1(c) * (4 * h) ** n for n, c in enumerate(cf)), arb(0)))
        tail = up(arb(4) / 3 * P**3 * (2 * P).cosh() / 4 ** (M + 1) * 4 / 3)
        R = arb("1.55")
        t = (1 + (R + 1 / R) / 2) / 2
        need(t < 1 + e, "ellipse pole")
        s = e * t / (1 + e - t)
        q = 1 + e + t
        al = 4 * t * q / (1 + e)
        da = 2 * (1 + e + 2 * t) / (1 + e)
        be = 2 * q * q / (e * (1 + e))
        db = 2 * q / (e * (1 + e))

        def envelope(cs, j):
            return up(
                sum(
                    (
                        ellnorm(c, R)
                        * hp[n - j]
                        * (1 if j == 0 else n if j == 1 else n * (n - 1))
                        for n, c in enumerate(cs)
                        if n >= j
                    ),
                    arb(0),
                )
            )

        cd = [chder(c) for c in cf]
        p = envelope(cf, 0)
        d = envelope(cd, 0)
        dd = envelope([chder(c) for c in cd], 0)
        E = up(
            envelope(cf, 2)
            + 3 * envelope(cf, 1)
            + 2 * al * envelope(cd, 1)
            + (al * al + 4 * s * be * be) * dd
            + (al * da + 3 * al + 4 * s * be * db + 10 * be) * d
            + 2 * p
            + arb(4) / 3 * p**3 * (2 * s.sqrt() * p).cosh()
        )
        f, f1, f2 = interpolate(mx + tail, E, self.N, R)
        rho = up(f + (1 + e) * f1)
        r2 = up((1 + e) ** 2 * f2 + 2 * (1 + e) * f1)
        return rho, r2

    def potential(self, cf, h, sub):
        # continuous time cells; absolute bounds for D2, signed bounds for V+|DV|
        c = arb_mat(cf)
        d = (self.D * c.transpose()).transpose()
        dd = (self.D * d.transpose()).transpose()
        dt = h / sub
        for j in range(sub):
            bt = (2 * j + 1 + ball(arb(1))) * dt / 2
            tv = arb_mat([[bt**i for i in range(len(cf))]])
            p, p1 = [(self.tm * (tv * U).transpose()).entries() for U in (c, d)]
            b = up(
                (1 + e) ** 2 * l1((tv * dd).entries())
                + 2 * (1 + e) * l1((tv * d).entries())
            )
            v = P = U = arb(0)
            for i, y in enumerate(self.r):
                a = p[i]
                u = a + geometry(self.tm[i, 1])[1] * p1[i]
                v = v.max(potential_bound(y, a, u))
                P = P.max(up(a))
                U = U.max(up(u))
            yield v, P, U, b


def scalar_rate(v, P, U, cap):
    return v + (16 * P + 4 * U) * cap + arb(20) / 3 * cap**2


def scaled_history(L, history):
    F, m1, m2 = history
    return [up(L * F / 2), up(L * L * F / 2), up(L * m1), up(L * L * m2)]


def advance(state, G, coeff, defect, dt):
    z, w, m, n = state
    v, P, U, b = coeff
    rho, r2 = defect
    cap = up(2 * z + dt * w + rho)
    for _ in range(15):
        a = scalar_rate(v, P, U, cap)
        exp = (arb_mat([[-1, 1, 0], [a, -2, rho], [0, 0, 0]]) * dt).exp()
        Z, W = [up(exp[i, 0] * z + exp[i, 1] * w + exp[i, 2]) for i in (0, 1)]
        if dt.exp() * Z < cap:
            break
        cap *= 2
    else:
        need(False, "scalar bootstrap")
    need(cap < arb("0.001"), "scalar range")
    F = up(a * cap + rho)
    mbar = up(m + 3 * F * dt)
    h2 = up(derivatives(P, U, b, cap, mbar, r2) + 11 * F)
    m = up((-dt).exp() * m + 3 * F * dt)
    n = up((-2 * dt).exp() * n + h2 * dt)
    T = arb_mat([[exp[i, j] for j in range(2)] for i in range(2)])
    return [Z, W, m, n], T * G


def propagate(history, mode=""):
    ctx.prec = 260
    L = arb("0.147306") if mode != "time" else arb("0.14730")
    need(L > 0 and L < 1, "trial cone")
    m = 68
    K = 40
    steps = [arb("0.04")] * 144
    if mode == "coarse":
        steps = [arb("0.25")] + steps[1:]
    mesh = Mesh(m)
    need(mesh.count > 0 and mesh.N > 0, "nonempty covering")
    old, j0 = first(mesh.g, L, -1 if mode == "sign" else 1)
    state = scaled_history(L, history)
    say(
        "trial ratio",
        L.str(10),
        "history field / radial derivative / velocity",
        row([state[0], state[3] / 8, state[3] / 3]),
    )
    say("scaled history Z W M1 M2", row(state))
    say("projection costs", row(j0))
    center = chval(old[0], arb(-1))
    say("initial center", center.str(12))
    need(center > 4 and center < 5, "plus orientation")
    if not mode:
        ceilings(state + [state[3]/8, state[3]/3],
                 "9.87e-21 1.46e-21 5.93e-20 1.96e-17 2.45e-18 6.51e-18", "history report")
        ceilings(j0, "3.57e-29 4.56e-23 4.56e-23 5.83e-17", "projection report")
    state = list(map(up, add(state, j0)))
    ctx.prec = 260
    G = arb_mat([[1, 0], [0, 1]])
    maxj = [arb(0)] * 4
    maxr = [arb(0)] * 2
    clock = arb(0)
    for i, h in enumerate(steps):
        cf, j, old = mesh.polynomial(old, h, K)
        state = list(map(up, add(state, j)))
        defect = mesh.defects(cf, h)
        need(all(z > 0 and z < arb("1e-10") for z in defect), "continuous residual")
        maxj = [x.max(y) for x, y in zip(maxj, j)]
        maxr = [x.max(y) for x, y in zip(maxr, defect)]
        sub = 4
        for coeff in mesh.potential(cf, h, sub):
            state, G = advance(state, G, coeff, defect, h / sub)
        clock += h
        if i < 2 or (i + 1) % 20 == 0 or i == len(steps) - 1:
            say(
                "step",
                i + 1,
                "time",
                clock.str(5),
                "V",
                coeff[0].str(5),
                "defects",
                row(defect),
                "state",
                row(state),
            )
    need(
        len(steps) == 144 and up(clock - arb("5.76")) < arb("1e-60"), "time accounting"
    )
    gain = [sum((abs(G[i, j]) for j in range(2)), arb(0)) for i in range(2)]
    say("largest jump costs", row(maxj))
    say("largest residual costs", row(maxr))
    say(
        "homogeneous row sums",
        row(gain),
        "digits",
        row([a.log() / arb(10).log() for a in gain]),
    )
    if not mode:
        ceilings(maxj, "4.05e-72 3.39e-32 3.39e-32 9.73e-28", "jump report")
        ceilings(maxr, "1.84e-23 2.01e-18", "residual report")
        ceilings(state, "1.54e-9 6.42e-9 4.82e-8 9.06e-7", "terminal report")
        ceilings(gain, "1.671e11 7.006e11", "gain report")
    return L, clock, old, state
