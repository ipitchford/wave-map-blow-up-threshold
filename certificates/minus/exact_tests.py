"""Exact tests of the functions that the certificate uses, against exact solutions or independent formulas.
mutations() replaces one function by a wrong version and requires the named test to fail."""

from flint import fmpq
import chebyshev
import estimates as B, disk as MF
from estimates import *


def ge(a, b, msg):
    need(
        arb(a).is_finite() and bool(arb(a) >= arb(b) * (1 - arb("1e-40"))), msg
    )  # a>=b, up to rounding when b is attained exactly


def le(a, b, msg):
    need(bool(arb(a) <= arb(b)), msg)


def adv(*a):
    z = B.advance(*a)
    need(z is not None, "propagator gave no bound")
    return z


def c1():  # d_phys=F/(2(T-t)): source F/(T-t)^3 from t=-infinity; Z=W=F/2 for all time
    F = arb("1e-9")
    Z, W = B.start_pair(F)
    ge(Z, F / 2, "history: displacement")
    ge(W, F / 2, "history: slope")
    le(max(Z, W, key=float), F / 2 * arb("1.000001"), "history: too large")
    for _ in range(50):
        Z, W = adv(Z, W, arb(0), arb(0), F, arb("0.01"))
    ge(Z, F / 2, "history: later displacement")
    ge(W, F / 2, "history: later slope")
    le(Z, F / 2 * arb("1.001"), "history: not sharp")


def DQ(p, d, y0):  # D(Q)(y0) for polynomials p,d of y, from the exact trigonometric formula
    ctx.cap = 2
    y = arb_series([y0, 1], 2)
    P = p(y)
    d_ = d(y)
    N = lambda z: (2 * y * z - (2 * y * z).sin()) / y**3
    V = 2 * (1 - (2 * y * P).cos()) / y**2
    Q = N(P + d_) - N(P) - V * d_
    return up(Q[0]).max(up(Q[0] + y0 * Q[1])), P, d_


def c2():  # remainder constants 16, 4 and 20/3, separately
    b = arb("1e-6")
    m = 10**6
    f = lambda b: lambda y: b * (1 - 2 * y ** (2 * m) / (2 * m + 1))
    zero = lambda y: y * 0
    one = arb(1)
    old = ctx.prec
    ctx.prec = 400
    r, _, _ = DQ(zero, f(b), one)
    ge(B.cub() * b**3, r, "cubic constant")
    ge(r, B.cub() * b**3 * arb("0.999"), "cubic constant not sharp")
    e = arb("1e-6") * b
    r, _, _ = DQ(f(b), f(e), one)
    bd = B.quad_const(b, b) * e**2 + B.cub() * e**3
    ge(bd, r, "quadratic constant (sum)")
    ge(r, bd * arb("0.999"), "quadratic constant (sum) not sharp")
    g = lambda y: b * y ** (2 * m) / (2 * m + 1)
    r, _, _ = DQ(g, lambda y: e + 0 * y, one)
    bd = B.quad_const(b / (2 * m + 1), b * arb(2 * m + 1) / (2 * m + 1)) * e**2 + B.cub() * e**3
    ge(bd, r, "quadratic constant (gradient)")
    ge(r, bd * arb("0.99"), "quadratic constant (gradient) not sharp")
    need(
        B.cub().contains(fmpq(20, 3)) and bool(abs(3 * B.cub() - 20) < arb("1e-80")),
        "cubic constant is not 20/3",
    )
    need(
        bool(B.quad_const(one, arb(0)) == 16) and bool(B.quad_const(arb(0), one) == 4),
        "quadratic constants are not 16 and 4",
    )
    ctx.prec = old


def c3():  # a pure velocity jump c at tau=0: X=c(t-t0), so Z=c e^{-tau}(1-e^{-tau}); a displacement jump c: Z=c e^{-tau}
    c = arb("1e-9")
    k = [c] + [arb(0)] * 4
    z = [arb(0)] * 5
    j1, _ = B.data_norms(k)
    ge(j1, c, "velocity jump norm")
    e = arb("1e-30")
    Z, W = B.add_jump(e, e, arb(0), arb(0), j1)
    T = arb("0.3")
    for _ in range(30):
        Z, W = adv(Z, W, arb(0), arb(0), arb(0), T / 30)
    ex = c * (-T).exp() * (1 - (-T).exp())
    ge(Z, ex, "velocity jump: slope")
    le(Z, ex * arb("1.001"), "velocity jump: not sharp")
    Z, W = B.add_jump(arb(0), arb(0), c, arb(0), arb(0))
    ge(Z, c, "displacement jump")
    Z, W = B.add_jump(arb(0), arb(0), arb(0), c, arb(0))
    ge(W, c, "displacement jump: slope")
    j0, j0b = B.data_norms([arb(0), c])
    # f=x(y): |f+Yf| and the Hessian bound sqrt(max(|a|,|b|)^2+b^2) sampled by independent series in y
    for i in range(1, 41):
        y0 = arb(i) / 40
        ctx.cap = 3
        y = arb_series([y0, 1], 3)
        s = y * y
        x = 2 * (1 + EPS) * s / (EPS + s) - 1
        b_ = x[1]
        a_ = 2 * x[1] + 2 * y0 * x[2]
        ge(j0, c * up(x[0] + y0 * x[1]), "jump: D(J0)")
        ge(j0b, c * (up(a_).max(up(b_)) ** 2 + b_ * b_).sqrt(), "jump: Hessian")


def c4():  # |T_n'(1)|=n^2: derivative scaling in chder, crude and supbounds
    for n in (3, 20, 60):
        t = [arb(0)] * n + [arb(1)]
        need(bool(up(chval(chder(t), arb(1)) - n * n) < arb("1e-30")), "chder")
        ge(B.crude(t)[1], n * n, "crude: first derivative")
        ge(B.crude(t)[2], arb(n * n * (n * n - 1)) / 3, "crude: second derivative")
        E = (RHO**n + RHO**-n) / 2
        r0, r1 = chebyshev.supbounds(arb(1), E, 260)
        ge(r0, 1, "supbounds: value")
        ge(r1, n * n, "supbounds: derivative")


def c5():  # propagator against exact solutions
    s = arb("0.02")
    a, b, r = arb("3e-20"), arb("1e-20"), arb("5e-20")  # v=6: roots 1,-4; Z=a e^s+b e^{-4s}-r/4, W=Z+Z'
    Zf = lambda t: a * t.exp() + b * (-4 * t).exp() - r / 4
    Wf = lambda t: 2 * a * t.exp() - 3 * b * (-4 * t).exp() - r / 4
    Z, W = adv(Zf(arb(0)), Wf(arb(0)), arb(6), arb(0), r, s)
    ge(Z, Zf(s), "propagator: linear Z")
    ge(W, Wf(s), "propagator: linear W")
    le(Z, Zf(s) * (1 + arb("1e-15")), "propagator: linear not sharp")
    le(W, Wf(s) * (1 + arb("1e-15")), "propagator: linear not sharp")
    al = (arb(3) / 10).sqrt()
    Z, W = adv(al, al, arb(0), arb(0), arb(0), arb("0.001"))
    ge(Z, al, "propagator: cubic Z")
    ge(W, al, "propagator: cubic W")  # X=al/(T-t) solves X''=(20/3)X^3
    c = arb("0.02")
    Z, W = adv(c, c, arb(0), 2 / c, arb(0), arb("0.001"))
    ge(Z, c, "propagator: quadratic Z")
    ge(W, c, "propagator: quadratic W")  # constant state c with coefficient 2/c
    h = arb("0.01")
    q = (-h).exp()
    Z, W = adv(arb(0), arb(1), arb(0), arb(1), arb(0), h)
    ge(
        W, q * q * (1 + h - 2 * (1 - q) + (1 - q * q) / 2), "propagator: quadratic growth"
    )  # from Z(s)>=e^{-s}(1-e^{-s}), which positivity gives


def c6():  # exports contain or dominate their parents
    x = arb(2).sqrt() + ball(arb("1e-60"))
    need(arb(MF.export(x)).contains(x), "export ball")
    v = up(arb(2).sqrt() * arb("1e-17"))
    need(arb(MF.export_up(v)) >= v, "export bound")
    need(Fraction(Decimal(ddn(v))) <= B._frac(v) <= Fraction(Decimal(dup(v))), "printed bounds")


def testcf():  # a non-solution of moderate size, moving in tau
    m = 80
    r = lambda k, s: (
        [arb(s) * arb((37 * (j + 3) * (k + 2)) % 11 - 5) / 50 / (1 + j) ** 2 for j in range(7)]
        + [arb(0)] * (m - 6)
    )
    cf = [r(0, "0.05"), r(1, "0.1"), r(2, "0.1"), r(3, "0.1")]
    return cf


def edgecf():  # small T_40(x)((1+x)/2)^20: sup|YR| is about 300 sup|R|, attained at the cone
    a = [arb(0)] * 40 + [arb("1e-6")]
    z = [arb(0)] * 81
    for _ in range(20):
        a = cmul(a, [arb(1) / 2, arb(1) / 2])
    return [(a + z)[:81], z, z]


def psi_y(cf, y, t):
    s = y * y
    x = 2 * (1 + EPS) * s / (EPS + s) - 1
    ps = [chval(c, x) for c in cf]
    K = len(cf)
    return [
        sum(
            (
                ps[k] * (arb(1) if q == 0 else arb(k) if q == 1 else arb(k * (k - 1))) * t ** (k - q)
                for k in range(q, K)
            ),
            y * 0,
        )
        for q in (0, 1, 2)
    ]


def dser(f):
    return arb_series([(k + 1) * f[k + 1] for k in range(3)], 3)


def c8(geo):  # V+|YV| pointwise and over a whole step, by independent series in y
    cf = [[80 * t for t in c] for c in testcf()]
    h = arb("0.02")
    win = B.potential(cf, geo, h, 4)
    mxv = [arb(0)] * 4
    mxq = [arb(0)] * 4
    for w in range(4):
        for tt in (w, w + 1):
            for i in range(1, 201):
                ctx.cap = 4
                y0 = arb(i) / 200
                y = arb_series([y0, 1], 4)
                p = psi_y(cf, y, h * tt / 4)[0]
                V = 2 * (1 - (2 * y * p).cos()) / y**2
                v = up(V[0] + up(y0 * V[1]))
                u = p[0] + y0 * p[1]
                ge(B.pot1(p[0], u, y0 * y0), v * (1 - arb("1e-20")), "potential: pointwise")
                mxv[w] = mxv[w].max(v)
                mxq[w] = mxq[w].max(16 * up(p[0]) + 4 * up(u))
        ge(win[w][0], mxv[w], "potential: window")
        ge(win[w][1], mxq[w], "quadratic constant: window")
        le(win[w][0], mxv[w] * arb("1.5"), "potential: not sharp")


def c9(geo):  # D(R) of a non-solution, by independent series in y
    h = arb("0.02")
    for cf, edge in ((edgecf(), True), (testcf(), False)):
        rho, mx = B.residual(cf, geo, h, 40)
        top = arb(0)
        for tt in range(5):
            for i in range(1, 201):
                ctx.cap = 4
                y0 = arb(i) / 200
                y = arb_series([y0, 1], 4)
                p, pt, ptt = psi_y(cf, y, h * tt / 4)
                y2 = arb_series([y0, 1], 3)
                d1 = dser(p)
                d2 = arb_series([d1[1], 2 * d1[2]], 2)
                ctx.cap = 2
                Y = arb_series([y0, 1], 2)
                c = lambda f: arb_series([f[0], f[1]], 2)
                d1 = c(d1)
                R = (
                    c(ptt)
                    + 3 * c(pt)
                    + 2 * Y * c(dser(pt))
                    + Y * Y * d2
                    + 4 * Y * d1
                    + 2 * c(p)
                    - d2
                    - 4 * d1 / Y
                    - (2 * Y * c(p) - (2 * Y * c(p)).sin()) / Y**3
                )
                top = top.max(up(R[0] + y0 * R[1])).max(up(R[0]))
        ge(rho, top, "residual: D(R)")
        edge and need(top > 100 * mx, "residual test: derivative does not dominate")
        edge or le(
            rho, 10**6 * top, "residual: far from sharp"
        )  # the derivative bound carries the factor K1^2 La, about 3e5


def time_tail(
    p, h, M, y, D=False
):  # T(y,h), or DT(y,h), for psi~=p(tau) constant in y, y real or complex, by the exact series in time. For such p, DN=p N_p-3N
    ser = acb_series if isinstance(y, acb) else arb_series
    ctx.cap = M + 1
    q = ser([2 * y * c for c in p], M + 1)
    f = (lambda q: (q * (1 - q.cos()) - 3 * (q - q.sin())) / y**3) if D else (lambda q: (q - q.sin()) / y**3)
    NM = f(q)
    P = sum((c * h**k for k, c in enumerate(p)), arb(0))
    return sum((NM[n] * h**n for n in range(M + 1)), y * 0) - f(2 * y * P)


def c11(
    geo,
):  # truncation in time: R=R_M+T. Both tail bounds against the exact T, and their use in the residual bound
    row = lambda c: [arb(c)] + [arb(0)] * 80
    seen = []
    keep, rt, et = chebyshev.supbounds, B.real_tail, B.ellipse_tail
    for p, h, M in (([arb(0), arb(10)], arb("0.02"), 1), ([arb(15), arb(-60), arb(90)], arb("0.02"), 8)):
        tN, tNY = B.real_tail([B.crude(row(c)) for c in p], h, M)
        P2 = sum((abs(c) * (2 * h) ** k for k, c in enumerate(p)), arb(0))
        for i in range(1, 41):
            y = arb(i) / 40
            ge(tN, up(time_tail(p, h, M, y)), "tail: value")
            ge(tNY, up(time_tail(p, h, M, y, True)), "tail: derivative")
            y = csqrt(geom(ellipse_box(10 * i, 400, 1)[1].mid())[0])
            ge(B.ellipse_tail(P2, up(y), M), up(time_tail(p, h, M, y)), "tail: value on the ellipse")
    cf = [row("0.3"), row("0.1")]
    h = arb("0.02")
    out = []

    def spy(mx, E, K):
        seen.append(E)
        return keep(mx, E, K)

    try:
        chebyshev.supbounds = spy
        for a, b, c in ((0, 0, 0), (1, 2, 0), (0, 0, 7)):
            B.real_tail = lambda *z: (arb(a), arb(b))
            B.ellipse_tail = lambda *z: arb(c)
            out.append(B.residual(cf, geo, h, 3)[0])
    finally:
        chebyshev.supbounds, B.real_tail, B.ellipse_tail = keep, rt, et
    need(len(seen) == 3, "tail: interpolation calls")
    ge(out[1], out[0] + 3 - arb("1e-20"), "tail: not added to the residual bound")
    ge(seen[2], seen[0] + 7 - arb("1e-20"), "tail: not added on the ellipse")


def c10(
    geo,
):  # arrival: exact values for E=x y^2 (|grad E|=3; the bound for the second derivative used by the program gives sqrt 40, the exact norm is 6), E_1=x; exact life span of al/(T-t)
    g = geo.g
    f = [t for t in (g.V2C * col([s * s * 0 + s for s in g.s])).entries()]
    one = [arb(1)] + [arb(0)] * 4
    A, Bb = B.final((f, one), arb(0), arb(0))
    ge(A, 3 - arb("1e-12"), "arrival A")
    le(A, arb("3.02"), "arrival A not sharp")
    ex = arb(40).sqrt() + 1
    ge(Bb, ex - arb("1e-12"), "arrival B")
    le(Bb, ex * arb("1.02"), "arrival B not sharp")
    A, Bb = B.final((f, one), arb(1), arb(2))
    ge(A, 4 - arb("1e-12"), "arrival: Z")
    ge(Bb, ex + 2 - arb("1e-12"), "arrival: W")
    al = (arb(3) / 10).sqrt()
    T = arb("1.3")
    t = B.lifespan(al / T, al / T**2)
    le(t, T, "life span too long")
    ge(t, T * arb("0.99"), "life span not sharp")


def table(geo):
    return [
        ("1 history from minus infinity", c1),
        ("2 remainder constants", c2),
        ("3 jumps", c3),
        ("4 Chebyshev derivative", c4),
        ("5 propagator", c5),
        ("6 exported bounds", c6),
        ("7 potential", lambda: c8(geo)),
        ("8 residual", lambda: c9(geo)),
        ("9 arrival", lambda: c10(geo)),
        ("10 truncation in time", lambda: c11(geo)),
    ]


def run_controls(geo, log):
    for n, f in table(geo):
        ctx.prec = 300
        f()
        log("PASS test", n)


def mutations(geo, log):  # (description, module, name, wrong version, test that must fail, its message)
    ad, qp, sp, rs, pt, sb, aj, dn, ls, fi, ex, rt = (
        B.advance,
        B.quad_const,
        B.start_pair,
        B.residual,
        B.potential,
        chebyshev.supbounds,
        B.add_jump,
        B.data_norms,
        B.lifespan,
        B.final,
        MF.export_up,
        B.real_tail,
    )
    one = lambda: arb(1)
    z = arb(0)
    L = [
        ("history halved", B, "start_pair", lambda F: (up(F / 4), up(F / 4)), 1, "history: displacement"),
        ("history slope omitted", B, "start_pair", lambda F: (up(F / 2), z), 1, "history: slope"),
        (
            "potential deleted in the propagator",
            B,
            "advance",
            lambda Z, W, v, q, r, d: ad(Z, W, z, q, r, d),
            5,
            "propagator: linear Z",
        ),
        (
            "quadratic term deleted in the propagator",
            B,
            "advance",
            lambda Z, W, v, q, r, d: ad(Z, W, v, z, r, d),
            5,
            "propagator: quadratic Z",
        ),
        (
            "quadratic term halved in the propagator",
            B,
            "advance",
            lambda Z, W, v, q, r, d: ad(Z, W, v, q / 2, r, d),
            5,
            "propagator: quadratic growth",
        ),
        (
            "residual deleted in the propagator",
            B,
            "advance",
            lambda Z, W, v, q, r, d: ad(Z, W, v, q, z, d),
            5,
            "propagator: linear Z",
        ),
        ("cubic constant 1", B, "cub", one, 2, "cubic constant"),
        ("cubic constant 1", B, "cub", one, 5, "propagator: cubic Z"),
        ("cubic constant 1", B, "cub", one, 9, "life span too long"),
        ("cubic constant 6.666", B, "cub", lambda: arb("6.666"), 2, "cubic constant"),
        ("cubic constant 6.6666666", B, "cub", lambda: arb("6.6666666"), 2, "cubic constant is not 20/3"),
        (
            "cubic constant 20/3-1e-82",
            B,
            "cub",
            lambda: arb(20) / 3 - arb("1e-82"),
            2,
            "cubic constant is not 20/3",
        ),
        (
            "quadratic constant 15.999",
            B,
            "quad_const",
            lambda a, u: up(arb("15.999") * up(a) + 4 * up(u)),
            2,
            "quadratic constant (sum)",
        ),
        (
            "quadratic constant 15.9999999",
            B,
            "quad_const",
            lambda a, u: up(arb("15.9999999") * up(a) + 4 * up(u)),
            2,
            "quadratic constants are not 16 and 4",
        ),
        (
            "quadratic constant 32/3 for 16",
            B,
            "quad_const",
            lambda a, u: up(arb(32) / 3 * up(a) + 4 * up(u)),
            2,
            "quadratic constant (sum)",
        ),
        (
            "quadratic gradient constant 2 for 4",
            B,
            "quad_const",
            lambda a, u: up(18 * up(a) + 2 * up(u)),
            2,
            "quadratic constant (gradient)",
        ),
        ("jumps deleted", B, "add_jump", lambda Z, W, a, b, c: (up(Z), up(W)), 3, "velocity jump: slope"),
        (
            "jump slope halved",
            B,
            "add_jump",
            lambda Z, W, a, b, c: (up(Z + a), up(W + b + c / 2)),
            3,
            "velocity jump: slope",
        ),
        (
            "residual derivative deleted",
            chebyshev,
            "supbounds",
            lambda m, E, K: (sb(m, E, K)[0], z),
            8,
            "residual: D(R)",
        ),
        (
            "residual derivative deleted",
            chebyshev,
            "supbounds",
            lambda m, E, K: (sb(m, E, K)[0], z),
            4,
            "supbounds: derivative",
        ),
        ("residual set to zero", B, "residual", lambda *a: (z, z), 8, "residual: D(R)"),
        (
            "ellipse allowance for the truncation omitted",
            B,
            "ellipse_tail",
            lambda *a: z,
            10,
            "tail: value on the ellipse",
        ),
        ("time tail omitted", B, "real_tail", lambda *a: (z, z), 10, "tail: value"),
        (
            "derivative of the time tail omitted",
            B,
            "real_tail",
            lambda *a: (rt(*a)[0], z),
            10,
            "tail: derivative",
        ),
        (
            "potential halved",
            B,
            "potential",
            lambda *a: [(v / 2, q) for v, q in pt(*a)],
            7,
            "potential: window",
        ),
        (
            "potential without |YV|",
            B,
            "pot1",
            lambda a, u, s: up(4 * a * a * sinc(s.sqrt() * a) ** 2) if bool(s > 0) else up(4 * a * a),
            7,
            "potential: pointwise",
        ),
        ("Z omitted on arrival", B, "final", lambda o, Z, W: fi(o, z, W), 9, "arrival: Z"),
        ("W omitted on arrival", B, "final", lambda o, Z, W: fi(o, Z, z), 9, "arrival: W"),
        ("export rounded down", MF, "export_up", lambda x, n=8: ddn(x, n), 6, "export bound"),
    ]
    T = table(geo)
    for d, mod, name, wrong, k, why in L:
        keep = getattr(mod, name)
        setattr(mod, name, wrong)
        ctx.prec = 300
        try:
            try:
                T[k - 1][1]()
            except CertError as e:
                need(str(e) == why, "%s: caught for another reason: %s" % (d, e))
                log("REJECT %s | test %d | %s" % (d, k, e))
            else:
                raise CertError('mutation "%s" not caught by test %d' % (d, k))
        finally:
            setattr(mod, name, keep)
    return len(L)
