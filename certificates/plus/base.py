"""Profile and mode equations with interval bounds."""

from flint import arb, acb, ctx, arb_series, acb_series, arb_mat, arb_poly


class CertError(Exception):
    pass


def need(cond, msg):  # cond must be a definite truth value
    if not bool(cond):
        raise CertError(msg)


def up(x):
    need(x.is_finite(), "nonfinite up argument")
    return arb(abs(x).upper())  # upper bound of |x|


def hi(x):
    need(x.is_finite(), "nonfinite hi argument")
    return arb(x.upper())  # signed upper endpoint


def lo_(x):
    need(x.is_finite(), "nonfinite lo_ argument")
    return arb(x.lower())  # signed lower endpoint


def amax(xs):
    m = arb(0)
    for x in xs:
        need(bool(x >= 0), "amax of a negative quantity")
        m = m.max(x)
    return hi(m)


def ball(e):
    need(bool(e >= 0), "negative radius")
    return arb(0, up(e))


def cball(e):
    return acb(ball(e), ball(e))


def horner(c, h):
    s = c[-1] * 0
    for a in reversed(c):
        s = s * h + a
    return s


def dhorner(c, h):
    s = c[-1] * 0
    for n in range(len(c) - 1, 0, -1):
        s = s * h + n * c[n]
    return s


def tails(
    C, q, r, N
):  # |sum_{n>N} u_n h^n| and |sum n u_n h^{n-1}|, |u_n| r^n<=C, q=h/r
    q = arb(q)
    need(C >= 0 and q >= 0 and q < 1 and r > 0, "tail hypotheses")
    t = C * q ** (N + 1) / (1 - q)
    d = C / r * ((N + 1) * q**N / (1 - q) + q ** (N + 1) / (1 - q) ** 2)
    return up(t), up(d)


def conv(a, b, n, lo=0):
    s = a[0] * b[0] * 0
    for k in range(lo, n + 1):
        s += a[k] * b[n - k]
    return s


class SC:  # incremental sin(2f), cos(2f) coefficients
    def __init__(s, f0):
        s.s = [(2 * f0).sin()]
        s.c = [(2 * f0).cos()]

    def push(s, f, n):  # needs f[0..n]
        a = arb(0)
        b = arb(0)
        for k in range(1, n + 1):
            a += k * f[k] * s.c[n - k]
            b += k * f[k] * s.s[n - k]
        s.s.append(2 * a / n)
        s.c.append(-2 * b / n)


def start0(c, N, y1):
    r = arb("0.036")
    F = arb("1.05")
    cu = up(c) * r
    for _ in range(40):
        F = up(
            cu + ((2 * F).sinh() - 2 * F + r * r / (1 - r * r) * (2 * F).sinh()) / 10
        )
    F = F * arb("1.001")
    need(
        cu + ((2 * F).sinh() - 2 * F + r * r / (1 - r * r) * (2 * F).sinh()) / 10 < F,
        "origin majorant",
    )
    f = [arb(0), arb(c)]
    S = SC(arb(0))
    S.push(f, 1)
    p = [arb(0), S.s[1]]  # p = sin2f/(1-y^2) coefs
    for n in range(2, N + 1):
        # sin2f_n = 2 f_n + rest ; (n(n+1)-2) f_n = rest + p_{n-2}
        f.append(arb(0))
        S.push(f, n)
        rest = S.s[n]
        fn = (rest + p[n - 2]) / (n * (n + 1) - 2)
        f[n] = fn
        S.s[n] = rest + 2 * fn
        # cos_n is unchanged since sin_0=0.
        p.append(S.s[n] + p[n - 2])
    q = arb(y1) / r
    t, d = tails(F, q, r, N)
    return (
        dict(f=f, cos=S.c, cosn=up((2 * F).cosh() - 1), r=r, F=F),
        horner(f, arb(y1)) + ball(t),
        (dhorner(f, arb(y1)) + ball(d)) * arb(y1) ** 2,
    )


def start1(be, N, t1):
    b = up(be)
    ok = False
    for rr in ("0.2", "0.16", "0.12", "0.1"):
        r = arb(rr)
        G = lambda P: (
            b * r + (arb("2.5") * r + 2 * r * r + r**3 / 2) * P + r / 4 * (2 * P).sinh()
        )
        for z in ("0.1", "0.15", "0.2", "0.25", "0.3", "0.4", "0.6", "0.8"):
            P = arb(z)
            if G(P) < P:
                ok = True
                break
        if ok:
            break
    need(ok, "cone majorant")
    f = [arb(0), arb(be)]
    S = SC(arb(0))
    S.push(f, 1)
    g = lambda k: f[k] if k >= 0 else arb(0)
    for n in range(2, N + 1):
        rhs = (
            (5 * (n - 1) * (n - 2) + 4 * (n - 1)) * g(n - 1)
            - (4 * (n - 2) * (n - 3) + 6 * (n - 2)) * g(n - 2)
            + ((n - 3) * (n - 4) + 2 * (n - 3)) * g(n - 3)
            - S.s[n - 1]
        )
        f.append(rhs / (2 * n * (n - 1)))
        S.push(f, n)
    q = arb(t1) / r
    t, d = tails(P, q, r, N)
    y = 1 - arb(t1)
    return (
        dict(f=f, cos=S.c, cosn=up((2 * P).cosh()), r=r, F=P),
        arb.pi() / 2 + horner(f, arb(t1)) + ball(t),
        -(dhorner(f, arb(t1)) + ball(d)) * y * y,
    )


def fstep(y0, f0, g0, sgn, N, ylim):
    # choose r, verify majorant, return node data and next values
    y0 = arb(y0)
    r = min(float(y0), 1 - float(y0)) * 0.6
    s0 = up((2 * f0).sin())
    c0 = up((2 * f0).cos())
    while True:
        R = arb(r)
        i2 = 1 / (y0 - R) ** 2
        j = (1 / (1 - y0 - R) + 1 / (1 + y0 - R)) / 2
        D = arb(0)
        ok = False
        G = lambda D: (
            R * i2 * (up(g0) + R * j * (s0 * (2 * D).cosh() + c0 * (2 * D).sinh()))
        )
        for z in (
            "0.05",
            "0.1",
            "0.2",
            "0.3",
            "0.4",
            "0.5",
            "0.65",
            "0.8",
            "1.0",
            "1.2",
            "1.5",
        ):
            D = arb(z)
            if G(D) < D:
                ok = True
                break  # invariant ball for the majorant recursion
        if ok:
            break
        r *= 0.8
    h = min(r / 3, abs(ylim - float(y0)))
    last = h >= abs(ylim - float(y0)) - 1e-18
    y1 = arb(ylim) if last else arb(float(y0) + sgn * h)
    H = y1 - y0
    iy2 = [1 / y0**2]
    for n in range(1, N + 1):
        iy2.append(iy2[-1] * (-1) * (n + 1) / n / y0)
    a = 1 / (1 - y0)
    b = 1 / (1 + y0)
    q = []
    pa, pb = a, b
    for n in range(N + 1):
        q.append((pa + (-1) ** n * pb) / 2)
        pa *= a
        pb *= b
    f = [f0]
    g = [g0]
    S = SC(f0)
    for n in range(N):
        f.append(conv(g, iy2, n) / (n + 1))
        g.append(conv(S.s, q, n) / (n + 1))
        S.push(f, n + 1)
    qq = up(H) / R
    Gn = up(g0) + R * j * (s0 * (2 * D).cosh() + c0 * (2 * D).sinh())
    t, _ = tails(D, qq, R, N)
    tg, _ = tails(up(Gn), qq, R, N)
    need(
        bool(ok)
        and bool(D > 0)
        and Gn >= 0
        and qq >= 0
        and qq < 1
        and 1 - y0 - R > 0
        and y0 - R > 0,
        "patch majorant",
    )
    nd = dict(
        y0=y0,
        H=H,
        y1=y1,
        r=R,
        cos=S.c,
        cosn=up(c0 * (2 * D).cosh() + s0 * (2 * D).sinh()),
        f=f,
        g=g,
        tf=t,
        tg=tg,
    )
    return nd, horner(f, H) + ball(t), horner(g, H) + ball(tg), last


YL, TR, YM = "0.01", "0.05", 0.3


def profile(c, be, N=100):
    L0, f, g = start0(c, N, YL)
    L = []
    y = 0.01
    y0 = arb(YL)
    while True:
        nd, f, g, last = fstep(y0, f, g, 1, N, YM)
        L.append(nd)
        y0 = nd["y1"]
        if last:
            break
    R0, F, G = start1(be, N, TR)
    R = []
    y0 = 1 - arb(TR)
    while True:
        nd, F, G, last = fstep(y0, F, G, -1, N, YM)
        R.append(nd)
        y0 = nd["y1"]
        if last:
            break
    return dict(L0=L0, L=L, R0=R0, R=R, gap=(f - F, g - G), fm=f, gm=g)


def vstart0(p, lam, N, y1):
    r = p["r"]
    c = p["cos"]
    v = [acb(0), acb(1)]
    A = lam * (lam + 1)
    B = 2 * (lam + 1)
    for n in range(2, N + 1):
        s = acb(0)
        for k in range(2, n):
            s += c[k] * v[n - k]
        s = 2 * s + ((n - 2) * (n - 3) + B * (n - 2) + A) * v[n - 2]
        v.append(s / (n * (n + 1) - 2))
    n = N + 1
    th = r * r * (1 + (up(B) * n + up(A)) / (n * (n + 1) - 2)) + 2 * p["cosn"] / (
        n * (n + 1) - 2
    )
    need(th < 1, "mode tail contraction")
    C = amax(up(v[k]) * r**k for k in range(N + 1))
    t, d = tails(C, arb(y1) / r, r, N)
    return horner(v, arb(y1)) + cball(t), dhorner(v, arb(y1)) + cball(d)


def vstart1(
    p, lam, N, t1
):  # lam * (smooth solution normalised to 1 at the cone); returns v, dv/dy
    r = p["r"]
    A2 = lam * (lam + 1)
    l1 = lam + 1
    C = [2 * x + 0 * lam for x in p["cos"]]
    C[0] -= A2
    C[1] += 2 * A2
    C[2] -= A2
    B = [2 * lam, 2 - 6 * l1, 6 * l1, -2 * l1]  # -(2(1-t) - 2 l1 (1-t)^3)
    v = [acb(lam), -C[0] / 2]
    for n in range(2, N + 1):
        m = n - 1
        s = acb(0)
        for k in range(0, n):
            s += C[k] * v[m - k]
        s += (-5 * m * (m - 1) + B[1] * m) * v[m]
        if n >= 3:
            s += (4 * (n - 2) * (n - 3) + B[2] * (n - 2)) * v[n - 2]
        if n >= 4:
            s += (-(n - 3) * (n - 4) + B[3] * (n - 3)) * v[n - 3]
        v.append(-s / (2 * n * (n - 1 + lam)))
    n = N + 1
    lo = arb(n) - 1 + lo_(lam.real).min(arb(0))
    need(lo > 0, "mode denominators")
    cn = 2 * p["cosn"] + up(A2) * (1 + r) ** 2
    th = (
        (arb(5) * r / 2 + 2 * r * r + r**3 / 2) * (n - 1) / lo
        + (up(B[1]) * r + up(B[2]) * r * r + up(B[3]) * r**3) / (2 * lo)
        + r * cn / (2 * n * lo)
    )
    need(th < 1, "mode tail contraction")
    K = amax(up(v[k]) * r**k for k in range(N + 1))
    t, d = tails(K, arb(t1) / r, r, N)
    return horner(v, arb(t1)) + cball(t), -(dhorner(v, arb(t1)) + cball(d))


def prep(nd, N):
    """lam-independent coefs: P=-(2/y-2 l1 y)/(1-y^2) = -2/(y(1-y^2)) + 2 l1 y/(1-y^2); Q=(A + 2cos2f/y^2)/(1-y^2)"""
    y0, r = nd["y0"], nd["r"]
    a = 1 / (1 - y0)
    b = 1 / (1 + y0)
    c = 1 / y0
    pa, pb, pc = a, b, c
    I = []
    Y = []
    J = []
    for n in range(N + 1):
        sg = (-1) ** n
        I.append((pa + sg * pb) / 2)
        Y.append((pa - sg * pb) / 2)
        J.append(sg * pc + Y[-1])
        pa *= a
        pb *= b
        pc *= c
    # 1/(y(1-y^2)) = 1/y + y/(1-y^2);  1/(y^2(1-y^2)) = 1/y^2 + 1/(1-y^2)
    K = [(-1) ** n * (n + 1) * c ** (n + 2) + I[n] for n in range(N + 1)]
    W = [2 * conv(nd["cos"], K, n) for n in range(N + 1)]
    nI = (1 / (1 - y0 - r) + 1 / (1 + y0 - r)) / 2
    nJ = 1 / (y0 - r) + nI
    nK = 1 / (y0 - r) ** 2 + nI
    need(nd["cosn"] >= 0 and nI > 0 and nJ > 0 and nK > 0, "coefficient norms")
    nd.update(I=I, Y=Y, J=J, W=W, nI=up(nI), nJ=up(nJ), nW=up(2 * nd["cosn"] * nK))


def vstep(nd, lam, v0, d0, N):
    l1 = lam + 1
    A = lam * l1
    P = [-2 * nd["J"][n] + 2 * l1 * nd["Y"][n] for n in range(N + 1)]
    Qc = [A * nd["I"][n] + nd["W"][n] for n in range(N + 1)]
    r = nd["r"]
    H = nd["H"]
    nP = 2 * nd["nJ"] + 2 * up(l1) * nd["nI"]
    nQ = up(A) * nd["nI"] + nd["nW"]
    th = r * nP / (N + 1) + r * r * nQ / (N * (N + 1))
    need(th < 1, "mode tail contraction")
    M = []
    for ini in ((1, 0), (0, 1)):
        v = [acb(ini[0]), acb(ini[1])]
        dv = [v[1]]
        for n in range(N - 1):
            s = sum((P[k] * dv[n - k] for k in range(n + 1)), acb(0))
            s += sum((Qc[k] * v[n - k] for k in range(n + 1)), acb(0))
            dv.append(s / (n + 1))
            v.append(dv[-1] / (n + 2))
        C = amax(up(v[k]) * r**k for k in range(N + 1))
        t, d = tails(C, up(H) / r, r, N)
        M.append((horner(v, H) + cball(t), dhorner(v, H) + cball(d)))
    return v0 * M[0][0] + d0 * M[1][0], v0 * M[0][1] + d0 * M[1][1]


def sols(p, lam, N):
    v, d = vstart0(p["L0"], lam, N, YL)
    for nd in p["L"]:
        v, d = vstep(nd, lam, v, d, N)
    V, D = vstart1(p["R0"], lam, N, TR)
    for nd in p["R"]:
        V, D = vstep(nd, lam, V, D, N)
    return v, d, V, D


def wr(p, lam, N):
    v, d, V, D = sols(p, lam, N)
    return v * D - d * V


def certified_profile(c0, b0, N, eps="1e-28"):
    """Root refinement, then an interval inclusion. Returns centres and a certified radius."""
    c, be = arb(c0), arb(b0)
    y2 = arb(YM) ** 2

    def jac(p):
        for nd in p["L"] + p["R"]:
            prep(nd, N)
        v, d, V, D = sols(p, acb(0), N)
        return v.real, V.real, d.real * y2, D.real * y2

    def slv(J, g):
        a, b, c_, d_ = J
        det = a * d_ - b * c_
        need(bool(det > 0) or bool(det < 0), "singular derivative matrix")
        return (d_ * g[0] - b * g[1]) / det, (a * g[1] - c_ * g[0]) / det

    for _ in range(7):
        p = profile(c, be, N)
        dx = slv(jac(p), p["gap"])
        c = (c - dx[0]).mid()
        be = (be - dx[1]).mid()
        if bool(up(dx[0]) < arb("1e-50")):
            break
    E = arb(0, arb(eps))
    g = profile(c, be, N)["gap"]
    J = jac(profile(c + E, be + E, N))
    dx = slv(J, g)
    nc, nb = c - dx[0], be - dx[1]
    need(
        bool((c + E).contains_interior(nc)) and bool((be + E).contains_interior(nb)),
        "interval inclusion for the profile",
    )
    return c, be, hi(up(dx[0]).max(up(dx[1])))
