"""Certified local unstable disk. See PLUS.md for coefficient and tail proofs."""

from pathlib import Path
import hashlib
from bounds import interpolate, derivatives, row, ceilings
import json, math
from spec import *


def say(*a):
    print(*a, flush=True)


def load_data():
    buf = (Path(__file__).resolve().parent / "sources/series.json").read_bytes()
    need(
        hashlib.sha256(buf).hexdigest()
        == "2b9662d86ea184bf485cb4f440e41b2d475c45bd5715adc73293e413324e40ef",
        "series digest",
    )
    d = json.loads(buf)
    need(
        d["m"] == 200
        and len(d["a"]) == 111
        and all(len(a) == 201 for a in d["a"] + [d["Z"]]),
        "series dimensions",
    )
    return d


def parameters():
    return arb(
        "6.33362532561945580975120280364780688460159137952436132946509"
    ).mid(), arb("1e-50")


def amplitude():
    return arb("0.36428") * arb("17.0738131031")


def departure(side=1):
    ctx.prec = 480
    d = load_data()
    an = [[arb(t).mid() for t in v] for v in d["a"]]
    lam, lr = parameters()
    need(side in (-1, 1) and arb("0.36428") < arb("0.37"), "departure")
    th = side * amplitude()
    C = Grid(200).V2C
    return [
        (
            C
            * (
                arb_mat([[th**n * (n * (lam + ball(lr))) ** j for n in range(111)]])
                * arb_mat(an)
            ).transpose()
        ).entries()
        for j in range(2)
    ]


def diagonal(l, a, Ya, YY, L):
    return YY + (2 * l + 3) * Ya + (l + 1) * (l + 2) * a - L


def kernel_series(U, EE):
    return 4 * U * U * EE


def comparison(n, lam, gmin, err):
    w = (n - 1) * lam * ((n + 1) * lam + 3 + gmin) - err
    need(w > 0, "maximum principle constant n=%d" % n)
    return 1 / w


def remainder(Q, Dl, emax):
    return Q * Dl * Dl * emax


def geometric_tail(q, M):
    return q ** (M + 1) / (1 - q)


def amplitude_tail(k, tF, emin, G, S, NBOX, qd):
    # The sum of spatial suprema needs one remainder for every box.
    X0 = tF / emin + G * S + NBOX * qd
    c = k * G
    need(c < 1, "tail contraction")
    X = up(k * X0 / (1 - c))
    return X, up(X0 + G * X), c


def derivative_cost(e0Y, mass, G, Ms, NBOX, Q, Dl, emax, r0):
    return up(e0Y + 2 * (mass + G * Ms + NBOX * Q * Dl**2 * emax**2 + r0))


def history_check(measured):
    history = [arb(s) for s in ("1.34e-19", "4.02e-19", "9e-16")]
    need(len(measured) == 3 and all(0 < a < b for a, b in zip(measured, history)),
         "history envelope")
    return history


def certify(mode=""):
    ctx.prec = 480
    FR = arb("0.37")
    FR2 = arb("0.70")
    tb = arb("17.0738131031")
    r = FR * tb
    R = FR2 * tb
    NP = 140

    d = load_data()
    m = d["m"]
    an = [[arb(t).mid() for t in v] for v in d["a"]]
    N = len(an) - 1
    M = 2 * N
    Zv = [arb(t).mid() for t in d["Z"]]
    need(mode in ("", "badlam"), "mode")
    c, b, rad = certified_profile(
        "21.7574141818783788336972776548941469847",
        "0.3056644114068017044322596126043921229",
        NP,
    )
    say("profile slopes and radius", c.str(30), b.str(30), rad.str(6))
    need(
        up(
            c
            + ball(rad)
            - arb("21.7574141818783788336972776548941469847187253609746240060253")
        )
        < arb("1e-59")
        and up(
            b
            + ball(rad)
            - arb("0.305664411406801704432259612604392122956512305607113034716027")
        )
        < arb("2e-61"),
        "profile identification",
    )
    p = profile(c + ball(rad), b + ball(rad), NP)
    for nd in p["L"] + p["R"]:
        prep(nd, NP)
    lt, LR = parameters()
    if mode == "badlam":
        lt += arb("1e-3")
    need(
        (lt - LR).mid() > lt - ball(LR).rad() and (lt + LR).mid() < lt + ball(LR).rad(),
        "mode bracket rounding",
    )
    wa, wb = [wr(p, acb((lt + z).mid()), NP).real for z in (-LR, LR)]
    say("matching determinant at mu +/- 1e-50", wa.str(4), wb.str(4))
    need(bool(wa * wb < 0), "no certified eigenvalue in the lam* ball")
    lam = lt + ball(LR)
    g = Grid(m)
    ctx.cap = M + 1
    C0, C1, C2 = coefrows(g, an)

    def resid(x, T):
        a, a1, a2 = [matvals(C, T) for C in (C0, C1, C2)]
        s, al, da, be, db = geom(x)
        y = csqrt(s)
        cx = isinstance(x, acb)
        ser = acb_series if cx else arb_series
        S = ser([2 * y * a[n] * rp[n] for n in range(N + 1)], M + 1).sin()
        y3 = 1 / y**3
        o = []
        for n in range(M + 1):
            if n <= N:
                l = n * lam
                Ya = al * a1[n]
                YY = al * al * a2[n] + al * da * a1[n]
                L = 4 * s * (be * be * a2[n] + be * db * a1[n]) + 10 * be * a1[n]
                o.append(
                    diagonal(l, a[n], Ya, YY, L) * rp[n]
                    - (2 * y * a[n] * rp[n] - S[n]) * y3
                )
            else:
                o.append(S[n] * y3)
        return o

    rp = [r**n for n in range(N + 1)]
    K = 760
    mx = [arb(0)] * (M + 1)
    E = [arb(0)] * (M + 1)
    need((RHO + 1 / RHO) / 2 < 1 + 2 * EPS, "spatial pole")
    for x, T in nodesT(K, m):
        for n, v in enumerate(resid(x, T)):
            mx[n] = mx[n].max(up(v))
    ctx.prec = 160
    for j in range(1500):
        T = ellipse_box(j, 1500, m)
        for n, v in enumerate(resid(T[1], T)):
            E[n] = E[n].max(up(v))
    ctx.prec = 480
    sb = [interpolate(mx[n], E[n], K, RHO) for n in range(M + 1)]
    rs = [t[0] for t in sb]
    rd = [t[1] * (1 + EPS) for t in sb]  # |Y f|<=(1+EPS)|f_x|
    say(
        "scaled residual coefficients 0, 1, max 2..220",
        row([rs[0], rs[1], max(rs[2:])]),
    )
    # --- n=0: sup|psi1-psi1~|, sup|Y(psi1-psi1~)| by power series comparison with the certified profile
    cz = [C0[0, k] for k in range(m + 1)]
    O = 101

    def tser(v):
        s = v * v
        t = (1 + EPS) * s / (EPS + s)
        return chval(cz, 2 * t - 1)

    def cauchy(yc, rd_):
        need(rd_**2 < yc**2 + EPS, "profile pole")
        w0 = arb(0)
        need(arb.pi() / 60 < arb("0.05249"), "arc width")
        for j in range(60):
            ang = arb((arb.pi() * (2 * j + 1) / 60).mid(), arb("0.0525"))
            w = acb(ang.cos(), ang.sin()) * rd_ + yc
            s = w * w
            t = (1 + EPS) * s / (EPS + s)
            x = 2 * t - 1
            q = (x * x - 1).sqrt()
            w0 = w0.max(up(x + q)).max(up(x - q))
        return up(sum((abs(cz[k]) * w0**k for k in range(m + 1)), arb(0)))

    e0 = arb(0)
    e0Y = arb(0)
    cover = []

    def piece(
        yc, hh, q, tl, tld, shift
    ):  # certified: |f_exact - q(h)|<=tl, |f'-q'|<=tld for |h|<=hh; f=psi1 (shift) or y psi1
        nonlocal e0, e0Y
        ctx.cap = O
        ctx.prec = 1100
        v = arb_series([yc, 1], O)
        P = tser(v)
        need(P.prec >= O, "power series truncation")
        ctx.prec = 480
        B = None
        for z in ("6", "4", "2.5", "1.6"):
            z = arb(z)
            if not shift and not bool(yc - z * hh > 0):
                continue
            S = cauchy(yc, z * hh)
            q0 = 1 / z
            t = up(S * q0**O / (1 - q0))
            td = up(
                S / (z * hh) * (O * q0 ** (O - 1) / (1 - q0) + q0**O / (1 - q0) ** 2)
            )
            B = (t, td) if B is None or bool(t < B[0]) else B
            break
        need(B is not None, "complex circle circle")
        f = arb_poly([P[k] for k in range(O)])
        f = f if shift else f * arb_poly([yc, 1])
        ylo = lo_(yc - hh)
        yhi = hi(yc + hh)
        dq = [
            (q[k] if k <= q.degree() else arb(0))
            - (f[k] if k <= f.degree() else arb(0))
            for k in range(max(O + 1, q.degree() + 1))
        ]
        A = sum((up(t) * hh**k for k, t in enumerate(dq)), arb(0))
        Ad = sum((k * up(t) * hh ** (k - 1) for k, t in enumerate(dq) if k), arb(0))
        if shift:
            e0 = e0.max(up(A + tl + B[0]))
            e0Y = e0Y.max(up(yhi * (Ad + tld + B[1])))
        else:  # psi=f/y; Y psi=f'-psi. truncated tail of P*y: y*tail(P)
            need(ylo > 0, "piece touches 0")
            a = up((A + tl) / ylo + 2 * B[0])
            e0 = e0.max(a)
            e0Y = e0Y.max(up(Ad + tld + 2 * B[0] + 2 * yhi * B[1] + a))

        cover.append((hi(yc - hh) if not shift else arb(0), lo_(yc + hh)))
        ctx.cap = M + 1

    def patch(y0, sg, co, H, tl, tld, ns=8):
        p0 = arb_poly(list(co))
        h = up(H) / (2 * ns)
        d_ = 1 if bool(H * sg > 0) else -1
        for i in range(ns):
            yc = (y0 + d_ * h * (2 * i + 1)).mid()
            hh = up(h * arb("1.0001"))
            need(up(yc - y0) + hh < up(H) * arb("1.001"), "profile patch radius")
            piece(yc, hh, p0(arb_poly([(yc - y0) * sg, sg])), tl, tld, False)

    yl = arb(YL)
    L0 = p["L0"]

    piece(
        arb(0),
        yl,
        arb_poly(list(L0["f"])[1:]),
        up(L0["F"] / L0["r"] * (yl / L0["r"]) ** NP / (1 - yl / L0["r"])),
        up(
            L0["F"]
            / L0["r"] ** 2
            * ((NP + 1) * (yl / L0["r"]) ** (NP - 1) / (1 - yl / L0["r"]) ** 2)
        ),
        True,
    )
    for nd in p["L"] + p["R"]:
        q = up(nd["H"]) * arb("1.001") / nd["r"]
        # Use 2 as the uniform bound for the nonconstant increment.
        patch(nd["y0"], 1, nd["f"], nd["H"], *tails(arb(2), q, nd["r"], NP))
    R0 = p["R0"]
    tr = arb(TR)
    t, td = tails(R0["F"], tr * arb("1.001") / R0["r"], R0["r"], NP)
    patch(arb(1), -1, [arb.pi() / 2] + list(R0["f"])[1:], tr, t, td)
    cover.sort(key=lambda u: u[0])
    e = arb(0)
    for u, w in cover:
        need(u <= e, "gap in the profile cover")
        e = e.max(w)
    need(e >= 1, "profile cover does not reach the cone")
    say("profile delta and Y delta ceilings", row([e0, e0Y]), len(cover), "patches")
    # --- weight e~: positivity, extrema, min 2Ye~/e~
    nb = 6000
    gmin = None
    emin = None
    emax = arb(0)

    ctx.prec = 200

    def tight(_, j, nb):  # j-th of nb closed boxes in phi covering [0,pi]
        P = arb.pi()
        ph = P * arb(2 * j + 1, 1) / (2 * nb)
        return ph

    def boxval(Cs, ph):  # Cs: list of (C,C') row-matrices; p(cos ph) enclosures
        x0 = ph.mid().cos()
        x = ph.cos()
        dx = x - x0
        T0_ = Tphi(ph.mid())
        T1 = Tphi(ph)
        return x, [
            [u + dx * v for u, v in zip(matvals(a, T0_), matvals(b_, T1))]
            for a, b_ in Cs
        ]

    Tphi = lambda ph: [(ph * k).cos() for k in range(m + 1)]
    matrixrow = lambda C, i: arb_mat([[C[i, k] for k in range(C.ncols())]])
    e_0, e_1, e_2 = matrixrow(C0, 1), matrixrow(C1, 1), matrixrow(C2, 1)
    for j in range(nb):
        x, ((ev,), (e1,)) = boxval([(e_0, e_1), (e_1, e_2)], tight(None, j, nb))
        need(ev > 0, "e~ not positive")
        al = geom(x)[1]
        q = lo_(2 * al * e1 / ev)
        lo = lo_(ev)
        gmin = q if gmin is None or q < gmin else gmin
        emin = lo if emin is None or lo < emin else emin
        emax = emax.max(up(ev))
    say("weight lower and upper, ratio lower", row([emin, emax, gmin]))
    # --- n=1: |e*-e~| : supersolutions Z on [0,.3], 1 on [.3,1]
    ctx.prec = 480
    Z0, Z1, Z2 = coefrows(g, [Zv])

    def rZ(x, T):
        s, al, da, be, db = geom(x)
        z, z1, z2 = [matvals(C, T)[0] for C in (Z0, Z1, Z2)]
        ps = matvals(matrixrow(C0, 0), T)[0]
        y = csqrt(s)
        V = (2 - 2 * (2 * y * ps).cos()) / s
        return (
            al * al * z2
            + al * da * z1
            + 15 * al * z1
            + 56 * z
            - (4 * s * (be * be * z2 + be * db * z1) + 10 * be * z1)
            - V * z
        )

    x1 = arb(1)
    sg = 1 if bool(rZ(x1, [arb(1)] * (m + 1)) > 0) else -1
    tgt = lambda x: sg * geom(x)[0] ** 2
    mz = arb(0)
    Ez = arb(0)
    for x, T in nodesT(K, m):
        mz = mz.max(up(rZ(x, T) - tgt(x)))
    ctx.prec = 200
    for j in range(1500):
        T = ellipse_box(j, 1500, m)
        Ez = Ez.max(up(rZ(T[1], T) - tgt(T[1])))
    ctx.prec = 480
    rz = interpolate(mz, Ez, K, RHO)[0]
    lo = None
    zmax = arb(0)
    ctx.prec = 200
    dV0 = 8 * (up(c) + 1) * e0  # |V(psi1)-V(psi1~)|<=8 sup|psi| e0
    for j in range(nb):
        x, ((z,), (z1,)) = boxval([(Z0, Z1), (Z1, Z2)], tight(None, j, nb))
        s, al = geom(x)[:2]
        if bool(s > arb("0.0901")):
            continue
        need(z > 0, "Z not positive")
        zmax = zmax.max(up(z))
        L = lo_(tgt(x) - rz - dV0 * up(z) + (lam - 6) * (2 * al * z1 + (lam + 9) * z))
        lo = L if lo is None or L < lo else lo
    ctx.prec = 480
    need(lo is not None and lo > 0, "Z is not a supersolution")
    v, dv = vstart0(p["L0"], acb(lam), NP, YL)
    for nd in p["L"]:
        v, dv = vstep(nd, acb(lam), v, dv, NP)
    y3 = arb(YM)
    s3 = y3 * y3
    x3 = 2 * (1 + EPS) * s3 / (EPS + s3) - 1
    T = Tat(x3, m)
    e3 = matvals(C0, T)[1]
    z3 = matvals(Z0, T)[0]
    need(z3 > 0 and s3 < arb("0.0901"), "barrier endpoint")
    dd = up(v.real / y3 - e3)
    r1 = up(rs[1] / r + dV0 * emax)
    e1 = up((dd / z3).max(r1 / lo) * zmax).max(
        up(dd + r1 / ((lam + 1) * (lam + 2) - 4 / s3))
    )
    need((lam + 1) * (lam + 2) - 4 / s3 > 0, "outer supersolution")
    say("barrier lower, match and global mode errors", row([lo, dd, e1]))
    # --- kernels: coefficients of F'(Psi~) and majorants
    ctx.prec = 200
    G = [arb(0)] * (M + 1)
    FM = GM = QM = V1s = qcs = arb(0)
    NBOX = 700
    PP = UU = maxch = arb(0)
    for j in range(NBOX):
        x, (a, a1) = boxval([(C0, C1), (C1, C2)], tight(None, j, NBOX))
        need(up(a[0]) + e0 <= up(c) + 1, "sup|psi1| exceeds f1 slope + 1")
        s, al = geom(x)[:2]
        s = s if bool(s > 0) else arb(up(s) / 2, up(s) / 2)
        y = up(s).sqrt()
        U = arb_series([a[n] * rp[n] for n in range(N + 1)], M + 1)
        W = 4 * s * U * U
        EE = arb_series([0], M + 1)
        Pw = arb_series([1], M + 1)
        Pr = up(sum((up(a[n]) * rp[n] for n in range(N + 1)), arb(0)))
        Wm = 4 * up(s) * Pr**2
        KK = 40
        for k in range(KK):
            EE += Pw * ((-1) ** k * 2 / arb(math.factorial(2 * k + 2)))
            Pw = Pw * W
        tl = up(2 * Wm**KK / arb(math.factorial(2 * KK + 2)) * Wm.exp())
        H = kernel_series(U, EE)
        h = up(4 * Pr**2 * tl)
        for n in range(M + 1):
            G[n] = G[n].max(up(H[n]) + h)
        PR = up(sum((up(a[n]) * R**n for n in range(N + 1)), arb(0)))
        ch = (2 * y * PR).cosh()
        maxch = maxch.max(up(ch))
        FM = FM.max(up(8 * PR**3 * ch / 6))
        GM = GM.max(up(4 * PR**2 * ch))
        QM = QM.max(up(8 * (Pr + 1) * (2 * y * (Pr + 1)).cosh()))
        PrY = up(sum((up(al * a1[n]) * rp[n] for n in range(N + 1)), arb(0)))
        V1s = V1s.max(
            up(16 * Pr * Pr + 8 * Pr * (Pr + PrY))
        )  # V<=4psi^2, |YV|<=8|psi||u|+2V, crude
        PP = PP.max(Pr)
        UU = UU.max(Pr + PrY)
        qcs = qcs.max(up(20 * Pr + 4 * PrY))
    ctx.prec = 480
    q = r / R
    need(R < tb and q < 1, "radii")
    tail = geometric_tail(q, M)
    tF = up(FM * tail)
    tG = up(GM * tail)
    sG = sum(G, arb(0))
    need(gmin > -10 and lam > 6 and lam < 7 and emin > 0, "weight checks")
    err = up((r1 + dV0 * emax) / emin) + dV0
    def Kn(n):
        return comparison(n, lam, gmin, err)

    need(err < 1, "weight residual")
    D = [up(e0 / emin), up(e1 / emin * r)]
    Q = QM / 2

    def solve(Dl):
        D2 = D[:2]
        qd = remainder(Q, Dl, emax)
        Gm = [arb(0), arb(0)]
        for n in range(2, M + 1):
            gn = up(
                rs[n] / emin
                + sum((G[j] * D2[n - j] for j in range(1, n + 1)), arb(0))
                + qd
            )
            Gm.append(gn)
            D2.append(up(Kn(n) * gn))
        S = sum(D2, arb(0))
        k = Kn(M + 1)
        X, GT, c_ = amplitude_tail(k, tF, emin, sG + tG, S, NBOX, qd)
        return up(S + X), D2, Gm, GT, c_

    Dl = 2 * solve(arb(0))[0]
    ok = None
    for _ in range(30):
        z = solve(Dl)
        if z[0] < Dl and Dl * emax < 1:
            ok = z
            break
        Dl *= 3
    need(ok is not None, "manifold majorant did not close")
    S, D2, Gm, GT, c_ = ok
    trial, returned = arb("3.104e-29"), arb("1.553e-29")
    back = solve(trial)[0]
    need(
        trial * emax < 1 and back < trial and back < returned and S < returned,
        "reported radii do not close",
    )
    Ms = up(S * emax)

    # Derivatives and the past history at the smaller departure.
    # On the R disk bound the first two dilation derivatives of the polynomial.
    def jet(radius):
        v = [
            sum((up(C0[n, i]) * radius**n for n in range(N + 1)), arb(0))
            for i in range(m + 1)
        ]
        h1 = sum((v[i] * i * i for i in range(m + 1)), arb(0))
        h2 = sum((v[i] * i**4 for i in range(m + 1)), arb(0))
        return up((1 + EPS) * h1), up((1 + EPS) ** 2 * h2 + 2 * (1 + EPS) * h1)

    B1, B2 = jet(R)
    PR = up(
        sum(
            (
                sum((up(C0[n, i]) for i in range(m + 1)), arb(0)) * R**n
                for n in range(N + 1)
            ),
            arb(0),
        )
    )
    # FM,GM are boxwise. |D N| <= GM |(1+D)p|+3 FM.
    A = PR + B1

    # Use boxwise |y p| instead of global PR in cosh below.
    Ch = maxch
    F1 = GM * A + 3 * FM
    F2 = 8 * PR * Ch * A * A + GM * (PR + 2 * B1 + B2) + 6 * F1 + 9 * FM
    r0 = up(sum(rs, arb(0)) + tF)
    r1 = up(sum(rd, arb(0)) + F1 * tail)
    r2 = up(
        sum(((1 + EPS) ** 2 * t[2] + 2 * (1 + EPS) * t[1] for t in sb), arb(0))
        + F2 * tail
    )
    # Applying the derivative lemma to each error ODE.

    mass = up(r * e1 * (lam + 1) * (lam + 2) + 3 * emax * (sum(Gm, arb(0)) + GT))
    MY = derivative_cost(e0Y, mass, sG + tG, Ms, NBOX, Q, Dl, emax, r0)
    MD = up(Ms + MY)
    F = up(V1s * MD + qcs * MD**2 + arb(20) / 3 * MD**3 + r0 + r1)
    M1 = up(3 * F)
    M2 = up((derivatives(PP, UU, jet(r)[1], MD, M1, r2) + 11 * F) / 2)
    say("disk trial and returned radii", row([Dl, S]))
    say("reported trial radius 3.104e-29 returns less than 1.553e-29")
    say("disk |d| |Yd| tail factor", row([Ms, MY, c_]))
    say("disk residual R DR D2R", row([r0, r1, r2]))
    say("old frame F M1 M2", row([F, M1, M2]))
    history = history_check([F, M1, M2])
    ceilings([e0, e0Y, emax, e1, c_, Ms, MY, r0, r1, r2],
             "4e-46 2e-45 1.001 7e-42 .0021 1.56e-29 5.58e-24 3e-28 1.85e-22 1.16e-16",
             "disk report")
    need(emin > arb(".00036") and lo > arb(".008"), "weight and barrier report")
    need(len(cover) == 513, "profile patch count")
    return history, lam
