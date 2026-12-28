"""The negative branch near the profile: psi=psi1+Sum_{n>=1} theta^n a_n on |theta|<=r, r=FR*theta_b, a_1=e*, e*(0)=1.
delta_n is exact minus stored. Bounds Sum r^n sup|delta_n|, Sum r^n sup|y delta_n'| and the source F of section 5."""

import json, math, os, hashlib
import estimates as BD
from estimates import dup, ddn
from chebyshev import *

fl = float
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "plus", "sources", "series.json")  # shared nodal data
SERIES = "2b9662d86ea184bf485cb4f440e41b2d475c45bd5715adc73293e413324e40ef"
MODES = {
    "": None,
    "badlam": "no certified eigenvalue in the lam* ball",
    "badterm": "manifold majorant did not close",
    "badprofile": "manifold majorant did not close",
}


class ExitState:  # the type only names the record; propagation.run() accepts its content by digest
    def __init__(o, rec):
        o.rec = rec


def export(x, n=80):  # decimal ball that provably contains x
    s = x.str(n)
    need(arb(s).contains(x), "exported ball does not contain its parent")
    return s


def export_up(x, n=8, rnd=dup):  # decimal number that provably dominates x
    s = rnd(x, n)
    need(lo_(arb(s)) >= x, "exported bound does not dominate its parent")
    return s


def run(mode="", log=print):
    need(mode in MODES, "unknown mode")
    say = log
    raw = open(DATA, "rb").read()
    need(hashlib.sha256(raw).hexdigest() == SERIES, "wrong digest for series.json")
    ctx.prec = 480
    FR = arb("0.5")
    FR2 = arb("0.70")
    tb = arb("17.0738131031")
    r = FR * tb
    R = FR2 * tb
    NP = 140
    LR = arb("1e-50")
    d = json.loads(raw)
    m = d["m"]
    an = [[arb(t).mid() for t in v] for v in d["a"]]
    N = len(an) - 1
    M = 2 * N
    Zv = [arb(t).mid() for t in d["Z"]]
    if mode == "badterm":
        an[7] = [x * arb("1.0001") for x in an[7]]
    if mode == "badprofile":
        an[0] = [x * (1 + arb("1e-6")) for x in an[0]]
    c, b, rad = certified_profile(
        "21.7574141818783788336972776548941469847", "0.3056644114068017044322596126043921229", NP
    )
    say("profile: slopes", export(c + ball(rad), 60), export(b + ball(rad), 60), "radius <=%s" % dup(rad, 2))
    p = profile(c + ball(rad), b + ball(rad), NP)
    for nd in p["L"] + p["R"]:
        prep(nd, NP)
    lt = arb("6.33362532561945580975120280364780688460159137952436132946509").mid()
    if mode == "badlam":
        lt += arb("1e-3")
    wa, wb = [wr(p, acb((lt + z).mid()), NP).real for z in (-LR, LR)]
    say("Wronskian at lam*-+1e-50:", wa.str(4), wb.str(4))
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
                    (YY + (2 * l + 3) * Ya + (l + 1) * (l + 2) * a[n] - L) * rp[n]
                    - (2 * y * a[n] * rp[n] - S[n]) * y3
                )
            else:
                o.append(S[n] * y3)
        return o

    rp = [r**n for n in range(N + 1)]
    K = 700
    mx = [arb(0)] * (M + 1)
    E = [arb(0)] * (M + 1)
    for x, T in nodesT(K, m):
        for n, v in enumerate(resid(x, T)):
            mx[n] = mx[n].max(up(v))
    ctx.prec = 160
    for j in range(1500):
        T = ellipse_box(j, 1500, m)
        for n, v in enumerate(resid(T[1], T)):
            E[n] = E[n].max(up(v))
    ctx.prec = 480
    sb = [supbounds(mx[n], E[n], K) for n in range(M + 1)]
    rs = [t[0] for t in sb]
    rd = [t[1] * (1 + EPS) for t in sb]  # |Y f|<=(1+EPS)|f_x|
    say(
        "residual r^n|res_n|: n=0 <=%s n=1 <=%s, n>=2 <=%s; with Y: sum <=%s"
        % (dup(rs[0], 2), dup(rs[1], 2), dup(amax(rs[2:]), 2), dup(sum(rd, arb(0)), 2))
    )
    # --- n=0: sup|psi1-psi1~|, sup|Y(psi1-psi1~)| by Taylor comparison with the certified profile
    cz = [C0[0, k] for k in range(m + 1)]
    O = 101

    def tser(v):
        s = v * v
        t = (1 + EPS) * s / (EPS + s)
        return chval(cz, 2 * t - 1)

    def cauchy(yc, rd_):
        w0 = arb(0)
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
        ctx.prec = 480
        B = None
        for z in ("1.6", "2.5", "4", "6"):
            z = arb(z)
            if not shift and not bool(yc - z * hh > 0):
                continue
            S = cauchy(yc, z * hh)
            q0 = 1 / z
            t = up(S * q0**O / (1 - q0))
            td = up(S / (z * hh) * (O * q0 ** (O - 1) / (1 - q0) + q0**O / (1 - q0) ** 2))
            B = (t, td) if B is None or bool(t < B[0]) else B
        need(B is not None, "Cauchy circle")
        f = P if shift else P * v
        ylo = lo_(yc - hh)
        yhi = hi(yc + hh)
        om = up(P[O - 1])
        dq = [
            (q[k] if k <= q.degree() else arb(0)) - (f[k] if k < O else arb(0))
            for k in range(max(O, q.degree() + 1))
        ]
        A = sum((up(t) * hh**k for k, t in enumerate(dq)), arb(0))
        Ad = sum((k * up(t) * hh ** (k - 1) for k, t in enumerate(dq) if k), arb(0))
        if not shift:
            A += om * hh**O
            Ad += O * om * hh ** (O - 1)  # order-O term of P*(yc+h), dropped by the truncated product
        if shift:
            e0 = e0.max(up(A + tl + B[0]))
            e0Y = e0Y.max(up(yhi * (Ad + tld + B[1])))
        else:  # psi=f/y; Y psi=f'-psi. truncated tail of P*y: y*tail(P)
            need(ylo > 0, "piece touches 0")
            a = up((A + tl) / ylo + 2 * B[0])
            e0 = e0.max(a)
            e0Y = e0Y.max(up(Ad + tld + 2 * B[0] + 2 * yhi * B[1] + a))
        cover.append((ylo if not shift else arb(0), yhi))
        ctx.cap = M + 1

    def patch(y0, sg, co, H, tl, tld, ns=16):
        p0 = arb_poly(list(co))
        h = up(H) / (2 * ns)
        d_ = 1 if bool(H * sg > 0) else -1
        for i in range(ns):
            yc = (y0 + d_ * h * (2 * i + 1)).mid()
            hh = up(h * arb("1.0001"))
            piece(yc, hh, p0(arb_poly([(yc - y0) * sg, sg])), tl, tld, False)

    yl = arb(YL)
    L0 = p["L0"]
    t, td = tails(L0["F"], yl / L0["r"], L0["r"], NP)
    t2 = up(t / yl * 2 * (NP + 1))
    piece(
        arb(0),
        yl,
        arb_poly(list(L0["f"])[1:]),
        up(L0["F"] / L0["r"] * (yl / L0["r"]) ** NP / (1 - yl / L0["r"])),
        up(L0["F"] / L0["r"] ** 2 * ((NP + 1) * (yl / L0["r"]) ** (NP - 1) / (1 - yl / L0["r"]) ** 2)),
        True,
    )
    for nd in p["L"] + p["R"]:
        q = up(nd["H"]) / nd["r"]
        patch(nd["y0"], 1, nd["f"], nd["H"], nd["tf"], up(nd["tf"] * ((NP + 1) / q + 1 / (1 - q)) / nd["r"]))
    R0 = p["R0"]
    tr = arb(TR)
    t, td = tails(R0["F"], tr / R0["r"], R0["r"], NP)
    patch(arb(1), -1, [arb.pi() / 2] + list(R0["f"])[1:], tr, t, td)
    cover.sort(key=lambda u: fl(u[0]))
    e = arb(0)
    for u, w in cover:
        need(u <= e, "gap in the profile cover")
        e = e.max(w)
    need(e >= 1, "profile cover does not reach the cone")
    say(
        "sup|psi1-psi1~|<=%s, sup|Y(psi1-psi1~)|<=%s (%d pieces cover [0,1])"
        % (dup(e0, 2), dup(e0Y, 2), len(cover))
    )
    # --- weight e~: positivity, extrema, min 2Ye~/e~
    nb = 6000
    gmin = None
    emin = None
    emax = arb(0)
    Ce = [C0[1, k] for k in range(m + 1)]
    ctx.prec = 200

    def tight(_, j, nb):  # j-th of nb closed boxes in phi covering [0,pi]
        P = arb.pi()
        ph = arb((P * (2 * j + 1) / (2 * nb)).mid(), up(P / (2 * nb)) * arb("1.0001"))
        return ph

    def boxval(Cs, ph):  # Cs: list of (C,C') row-matrices; p(cos ph) enclosures
        x0 = ph.mid().cos()
        x = ph.cos()
        dx = x - x0
        T0_ = Tphi(ph.mid())
        T1 = Tphi(ph)
        return x, [[u + dx * v for u, v in zip(matvals(a, T0_), matvals(b_, T1))] for a, b_ in Cs]

    Tphi = lambda ph: [(ph * k).cos() for k in range(m + 1)]
    row = lambda C, i: arb_mat([[C[i, k] for k in range(C.ncols())]])
    e_0, e_1, e_2 = row(C0, 1), row(C1, 1), row(C2, 1)
    for j in range(nb):
        x, ((ev,), (e1,)) = boxval([(e_0, e_1), (e_1, e_2)], tight(None, j, nb))
        need(ev > 0, "e~ not positive")
        al = geom(x)[1]
        q = lo_(2 * al * e1 / ev)
        lo = lo_(ev)
        gmin = q if gmin is None or q < gmin else gmin
        emin = lo if emin is None or lo < emin else emin
        emax = emax.max(up(ev))
    say("e~>0: min >=%s max <=%s, min 2Ye~/e~ >= %s" % (ddn(emin, 4), dup(emax, 5), ddn(gmin, 6)))
    # --- n=1: |e*-e~| : supersolutions Z on [0,.3], 1 on [.3,1]
    ctx.prec = 480
    Z0, Z1, Z2 = coefrows(g, [Zv])

    def rZ(x, T):
        s, al, da, be, db = geom(x)
        z, z1, z2 = [matvals(C, T)[0] for C in (Z0, Z1, Z2)]
        ps = matvals(row(C0, 0), T)[0]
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
    rz = supbounds(mz, Ez, K)[0]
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
    dd = up(v.real / y3 - e3)
    r1 = up(rs[1] / r + dV0 * emax)
    e1 = up((dd / z3).max(r1 / lo) * zmax).max(up(dd + r1 / ((lam + 1) * (lam + 2) - 4 / s3)))
    need((lam + 1) * (lam + 2) - 4 / s3 > 0, "outer supersolution")
    say("L_{lam*}Z>=%s; |e*-e~|(.3)<=%s; sup|e*-e~|<=%s" % (ddn(lo, 3), dup(dd, 3), dup(e1, 3)))
    # --- kernels: coefficients of F'(Psi~) and majorants
    ctx.prec = 200
    G = [arb(0)] * (M + 1)
    FM = GM = QM = FY = PY = V1s = qcs = arb(0)
    NBOX = 700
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
        H = 4 * U * U * EE
        h = up(4 * Pr**2 * tl)
        for n in range(M + 1):
            G[n] = G[n].max(up(H[n]) + h)
        PR = up(sum((up(a[n]) * R**n for n in range(N + 1)), arb(0)))
        PRY = up(sum((up(al * a1[n]) * R**n for n in range(N + 1)), arb(0)))
        ch = (2 * y * PR).cosh()
        FM = FM.max(up(8 * PR**3 * ch / 6))
        GM = GM.max(up(4 * PR**2 * ch))
        FY = FY.max(up(4 * PR**2 * ch * PRY + 4 * PR**3 * ch))
        QM = QM.max(up(8 * (Pr + 1) * (2 * y * (Pr + 1)).cosh()))
        PrY = up(sum((up(al * a1[n]) * rp[n] for n in range(N + 1)), arb(0)))
        V1s = V1s.max(up(16 * Pr * Pr + 8 * Pr * (Pr + PrY)))  # V<=4psi^2, |YV|<=8|psi||u|+2V, crude
        qcs = qcs.max(BD.quad_const(Pr, Pr + PrY))
    ctx.prec = 480
    q = r / R
    need(R < tb and q < 1, "radii")
    tF = up(FM * q ** (M + 1) / (1 - q))
    tG = up(GM * q ** (M + 1) / (1 - q))
    tY = up(FY * q ** (M + 1) / (1 - q))
    sG = sum(G, arb(0))
    err = up((r1 + dV0 * emax) / emin) + dV0
    Kn = lambda n: (lambda w: (need(w > 0, "maximum principle constant n=%d" % n), 1 / w)[1])(
        (n - 1) * lam * ((n + 1) * lam + 3 + gmin) - err
    )
    D = [up(e0 / emin), up(e1 / emin * r)]
    Q = QM / 2

    def solve(Dl):
        D2 = D[:2]
        qd = Q * Dl * Dl * emax
        Gm = [arb(0), arb(0)]
        for n in range(2, M + 1):
            gn = up(rs[n] / emin + sum((G[j] * D2[n - j] for j in range(1, n + 1)), arb(0)) + qd)
            Gm.append(gn)
            D2.append(up(Kn(n) * gn))
        S = sum(D2, arb(0))
        k = Kn(M + 1)
        X0 = (
            tF / emin + (sG + tG) * S + NBOX * qd
        )  # sum over n of sup_y <= sum over the NBOX boxes of the boxwise coefficient majorant
        c_ = k * (sG + tG)
        need(c_ < 1, "tail contraction")
        X = up(k * X0 / (1 - c_))
        return up(S + X), D2, Gm, up(X0 + (sG + tG) * X), c_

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
    Ms = up(S * emax)

    # --- derivative bound (Lemma 3)
    def w(l, c=arb("1.35")):  # min over the split point y^2=c/l
        yy = (c / l).min(arb("0.6"))
        a = yy * (-l * (1 - yy).log()).exp() / 5
        b_ = 1 / (2 * l) + 3 / (4 * l * l * yy) + 3 / (8 * l**3 * yy * yy)
        return up(a.max(b_))

    V0 = up(4 * (up(c) + 1) ** 2)
    MY = e0Y
    l = lam
    MY += w(l) * r * (((l + 1) * (l + 2) + V0) * e1 + r1)
    for n in range(2, M + 1):
        l = n * lam
        MY += w(l) * emax * (((l + 1) * (l + 2) + V0) * D2[n] + Gm[n])
    l = (M + 1) * lam
    MY += w(l) * emax * (((l + 1) * (l + 2) + V0) * Kn(M + 1) + 1) * GT
    MY = up(MY)
    MD = up(Ms + MY)
    say(
        "CLOSED: trial radius %s, returned %s; Sum r^n|delta_n|<=%s, Sum r^n|Y delta_n|<=%s, tail contraction <=%s"
        % (ddn(Dl, 4), dup(S, 4), dup(Ms, 3), dup(MY, 3), dup(c_, 3))
    )
    Dtry, Dret = "2.662e-24", "1.332e-24"
    back = solve(arb(Dtry))[0]
    need(
        arb(Dtry) * emax < 1 and back < arb(Dtry) and back < arb(Dret) and S < arb(Dret),
        "reported radii do not close",
    )
    say("REPORTED: trial radius %s returns less than %s" % (Dtry, Dret))
    rho = up(sum(rs, arb(0)) + sum(rs, arb(0)) + sum(rd, arb(0)) + 2 * tF + tY)
    F = up(V1s * MD + qcs * MD**2 + BD.cub() * MD**3 + rho)
    say("V1<=%s; residual with gradient <=%s; SOURCE BOUND F<=%s" % (dup(V1s, 6), dup(rho, 3), dup(F, 5)))
    O_ = dict(
        status="CERTIFIED",
        F=export_up(F),
        FR="0.5",
        m=m,
        theta_b="17.0738131031",
        profile=[export(c + ball(rad)), export(b + ball(rad))],
        lam=export(lam),
    )
    for nm, sg_ in (
        ("minus", -1),
        ("plus", 1),
    ):  # exit states as balls: propagation.py never reads the raw series
        th = sg_ * r
        for key, j in (("psi", 0), ("psi_tau", 1)):
            O_[nm + "_" + key] = [
                export(t)
                for t in (
                    g.V2C
                    * col(
                        [
                            sum((an[n][i] * th**n * (n * lam) ** j for n in range(N + 1)), arb(0))
                            for i in range(m + 1)
                        ]
                    )
                ).entries()
            ]
    O_["sha256"] = digest(O_)
    return ExitState(O_)
