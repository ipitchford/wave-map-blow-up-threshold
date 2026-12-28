"""The constants and bounds that carry the propagation proof, as named functions. disk.py and propagation.py
call them through this module, and exact_tests.py tests these same objects against exact solutions."""

from fractions import Fraction
from decimal import Decimal, Context, ROUND_CEILING, ROUND_FLOOR
import chebyshev
from chebyshev import *


# ---- outward decimal rounding, checked by ball arithmetic
def _frac(x):
    m, e = x.man_exp()
    return Fraction(int(m)) * Fraction(2) ** int(e)


def _dec(q, n, mode):
    c = Context(prec=n, rounding=mode)
    return str(c.divide(Decimal(q.numerator), Decimal(q.denominator)))


def dup(x, n=6):  # decimal string >= x
    s = _dec(_frac(arb(x.upper())), n, ROUND_CEILING)
    need(Fraction(Decimal(s)) >= _frac(arb(x.upper())), "outward rounding up")
    return s


def ddn(x, n=6):  # decimal string <= x
    s = _dec(_frac(arb(x.lower())), n, ROUND_FLOOR)
    need(Fraction(Decimal(s)) <= _frac(arb(x.lower())), "outward rounding down")
    return s


# ---- nonlinear remainder: D(Q) <= (QA|psi~|+QU|u~|)D^2 + CUB D^3   (section 2)
QA, QU = arb(16), arb(4)


def cub():
    return arb(20) / 3


def quad_const(a, u):
    return up(QA * up(a) + QU * up(u))


# ---- Lemma 4: scaled starting pair
def start_pair(F):
    return up(F / 2), up(F / 2)


# ---- jumps: displacement jump j0=sup|grad J0|, slopes sup|grad^2 J0|, sup|grad J1|
def add_jump(Z, W, j0, j0b, j1):
    return up(Z + j0), up(W + j0b + j1)


# ---- one window of Z'=-Z+W, W'=-2W+(v+qc Z+CUB Z^2)Z+rho ; None if the a-priori bound cannot be verified
def advance(Z, W, v, qc, rho, dt):
    Zm = up(Z * 2 + W * dt + rho)
    for _ in range(12):
        vh = v + qc * Zm + cub() * Zm * Zm
        ex = (arb_mat([[-1, 1, 0], [vh, -2, rho], [0, 0, 0]]) * dt).exp()
        Zn = ex[0, 0] * Z + ex[0, 1] * W + ex[0, 2]
        Wn = ex[1, 0] * Z + ex[1, 1] * W + ex[1, 2]
        if bool(dt.exp() * Zn < Zm):
            return up(Zn), up(Wn)
        Zm *= 2
        if not bool(Zm < 1):
            return None
    return None


# ---- Chebyshev helpers
def cmul(a, b):
    o = [arb(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            w = u * v / 2
            o[i + j] += w
            o[abs(i - j)] += w
    return o


def Ych(c):  # Y p = al p', al=4tq/(1+EPS)=2(1+x)(1+EPS-(1+x)/2)/(1+EPS)
    e = 1 + EPS
    A = [(e - arb("0.75")) * 2 / e, (e - 1) * 2 / e, -arb("0.25") * 2 / e]
    return cmul(A, chder(c))


def add(*cs):
    n = max(map(len, cs))
    return [sum((c[k] for c in cs if k < len(c)), arb(0)) for k in range(n)]


def scal(a, c):
    return [a * t for t in c]


def crude(c):  # sup|f|, |f_x|, |f_xx| on [-1,1] from coefficients
    return (
        up(sum((up(t) for t in c), arb(0))),
        up(sum((k * k * up(t) for k, t in enumerate(c)), arb(0))),
        up(sum((k**2 * (k * k - 1) * up(t) / 3 for k, t in enumerate(c) if k), arb(0))),
    )


def data_norms(c):  # crude bounds for max(|f|,|f+Yf|) and |grad^2(x f)|
    f, f1, f2 = crude(c)
    e = 1 + EPS
    b = 2 * e / EPS
    db = 2 / EPS
    fs = b * f1
    fss = b * b * f2 + b * db * f1
    Bb = 2 * fs
    A = 6 * fs + 4 * fss
    return up(f + e * f1), up((A * A + Bb * Bb).sqrt())


def sinc(z):  # sin z/z on a real ball: exact formula away from 0, 1-z^2/6 <= sinc <= 1 near 0
    if bool(abs(z) > arb("0.3")):
        return z.sin() / z
    q = up(z) ** 2 / 6
    need(q < 1, "sinc ball too wide")
    return arb(1) - arb(up(q / 2).mid(), up(q / 2))


def pot1(a, u, s):  # upper bound of V+|YV| for psi~ in a, psi~+Y psi~ in u, y^2 in s
    y = s.sqrt() if bool(s > 0) else (lambda q: arb(q.mid(), up(q)))(up(up(s).sqrt() / 2))
    V = 4 * a * a * sinc(y * a) ** 2
    WW = 8 * a * u * sinc(2 * y * a)
    return hi(WW - V).max(hi(3 * V - WW)).max(arb(0))


# ---- tables that depend only on (m,K1,nbE,nphi)
class Geo:
    def __init__(o, m, K1=260, nbE=400, nphi=800):
        o.m, o.K1, o.nbE, o.nphi = m, K1, nbE, nphi
        P = arb.pi()
        o.g = Grid(m)
        o.D1 = o.g.dmat()
        o.dl = up(P / (2 * nphi))
        ph = [P * (2 * j + 1) / (2 * nphi) for j in range(nphi)]
        o.TM = arb_mat([[(p * k).cos() for k in range(m + 3)] for p in ph])
        o.SM = arb_mat([[(p * k).sin() for k in range(m + 3)] for p in ph])
        o.s = [geom(arb(p.mid(), up(arb(p.rad())) + o.dl).cos())[0] for p in ph]
        o.nd = [(x, T[: m + 1], geom(x)) for x, T in nodesT(K1, m)]
        o.NM = arb_mat([t[1] for t in o.nd]).transpose()
        o.ell = [ellipse_box(j, nbE, m) for j in range(nbE)]
        o.EMr = arb_mat([[t.real for t in T] for T in o.ell]).transpose()
        o.EMi = arb_mat([[t.imag for t in T] for T in o.ell]).transpose()


# ---- R=R_M+T, R_M the part of time degree <=M. T comes from N only, |N(y,p)|<=(4/3)|p|^3 cosh(2|y p|), by Cauchy estimates in time
def real_tail(
    ca, h, M
):  # |T| and |Y T| for 0<=y<=1, 0<=t<=h, from the circle |t|=3h; ca[k] bounds p_k and its x-derivatives
    RT = 3 * h
    K = len(ca) - 1
    PR = up(sum((ca[k][0] * RT**k for k in range(K + 1)), arb(0)))
    PY = up(sum(((1 + EPS) * ca[k][1] * RT**k for k in range(K + 1)), arb(0)))
    ch = (2 * PR).cosh()
    qq = (h / RT) ** (M + 1) / (1 - h / RT)
    return up(8 * PR**3 * ch / 6 * qq), up((4 * PR**2 * PY + 4 * PR**3) * ch * qq)


def ellipse_tail(P2, Ye, M):
    return up(
        4 * P2**3 * (2 * Ye * P2).cosh() / 3 / arb(2) ** M
    )  # |T| on one arc, 0<=t<=h, from the circle |t|=2h: |p|<=P2 there, |y|<=Ye


# ---- D(R) over a whole step: psi~=Sum_k p_k(x)(tau-tau_i)^k, coefficient rows cf[k]
def residual(cf, geo, h, M):
    cap = ctx.cap
    ctx.cap = M + 1  # every series is truncated at the global cap, so set it here
    try:
        return _residual(cf, geo, h, M)
    finally:
        ctx.cap = cap


def _residual(cf, geo, h, M):
    K = len(cf) - 1
    need(M >= K and arb_series([0] * M + [1], M + 1)[M] == 1, "series length")
    hp = [h**k for k in range(M + 3)]
    C = arb_mat(cf)
    Cd = (geo.D1 * C.transpose()).transpose()
    Cdd = (geo.D1 * Cd.transpose()).transpose()
    A0, A1, A2 = C * geo.NM, Cd * geo.NM, Cdd * geo.NM

    def rcoef(p, p1, p2, gm, n):
        s, al, da, be, db = gm
        q = lambda v, i: v[i] if i <= K else v[0] * 0
        Y = lambda i: al * q(p1, i)
        return (
            (n + 2) * (n + 1) * q(p, n + 2)
            + (n + 1) * (3 * q(p, n + 1) + 2 * Y(n + 1))
            + al * al * q(p2, n)
            + al * da * q(p1, n)
            + 3 * Y(n)
            + 2 * q(p, n)
            - (4 * s * (be * be * q(p2, n) + be * db * q(p1, n)) + 10 * be * q(p1, n))
        )

    mx = arb(0)
    for i, (x, T, gm) in enumerate(geo.nd):
        p = [A0[k, i] for k in range(K + 1)]
        p1 = [A1[k, i] for k in range(K + 1)]
        p2 = [A2[k, i] for k in range(K + 1)]
        y = gm[0].sqrt()
        y3 = 1 / y**3
        S = arb_series([2 * y * p[k] * hp[k] for k in range(K + 1)], M + 1).sin()
        t = arb(0)
        for n in range(M + 1):
            t += up(rcoef(p, p1, p2, gm, n) * hp[n] - ((2 * y * p[n] * hp[n] if n <= K else 0) - S[n]) * y3)
        mx = mx.max(up(t))
    tN, tNY = real_tail([crude(c) for c in cf], h, M)
    pr = ctx.prec
    ctx.prec = 160
    Bs = [(X * geo.EMr, X * geo.EMi) for X in (C, Cd, Cdd)]
    E = arb(0)
    tb_ = arb(h / 2, up(h / 2))
    for i in range(geo.nbE):  # ellipse, all tau in [0,h] at once: |R_M|<=|R|+|T| on each arc
        pv = [[acb(U[k, i], V[k, i]) for k in range(K + 1)] for U, V in Bs]
        gm = geom(geo.ell[i][1])
        y = csqrt(gm[0])
        ps = horner(pv[0], tb_)
        L = horner([rcoef(*pv, gm, n) for n in range(K + 1)], tb_)
        P2 = up(sum((up(pv[0][k]) * (2 * h) ** k for k in range(K + 1)), arb(0)))
        E = E.max(
            up(up(L) + up(8 * up(ps) ** 3 * (2 * up(y) * up(ps)).cosh() / 6) + ellipse_tail(P2, up(y), M))
        )
    ctx.prec = pr
    r0, r1 = chebyshev.supbounds(mx, E, geo.K1)
    return up(r0 + (1 + EPS) * r1 + tN + tNY), mx  # both inputs bound R_M; then max(|R|,|R+YR|)


# ---- sup V1 and the quadratic constant on nsub time windows covering the step
def potential(cf, geo, h, nsub):
    m, K = geo.m, len(cf) - 1
    cu = [add(c, Ych(c)) for c in cf]
    pad = lambda c: list(c) + [arb(0)] * (m + 3 - len(c))
    hp = [h**k for k in range(K + 1)]
    pr = ctx.prec
    ctx.prec = 128
    kk = range(m + 3)
    out = []

    def fam(Cm):
        c2 = up(sum((sum((k * k * up(Cm[n, k]) for k in kk), arb(0)) * hp[n] for n in range(K + 1)), arb(0)))
        t2 = up(
            sum(
                (n * (n - 1) * hp[n - 2] * sum((up(Cm[n, k]) for k in kk), arb(0)) for n in range(2, K + 1)),
                arb(0),
            )
        )
        c1t = up(
            sum(
                (n * hp[n - 1] * sum((k * up(Cm[n, k]) for k in kk), arb(0)) for n in range(1, K + 1)), arb(0)
            )
        )
        return c2, t2, c1t

    Cs = [arb_mat([pad(c) for c in X]) for X in (cf, cu)]
    fa = [fam(X) for X in Cs]
    dt = h / nsub
    hd = up(dt / 2)
    dl = geo.dl
    for w in range(nsub):
        tc = dt * (2 * w + 1) / 2
        tv = [tc**n for n in range(K + 1)]
        td = [n * tc ** (n - 1) if n else arb(0) for n in range(K + 1)]
        box = []
        for Cm, (c2, t2, c1t) in zip(Cs, fa):
            e = (arb_mat([tv]) * Cm).entries()
            et = (arb_mat([td]) * Cm).entries()
            V = geo.TM * arb_mat([[e[k], et[k]] for k in kk])
            dv = (geo.SM * col([k * e[k] for k in kk])).entries()
            box.append(
                [
                    V[j, 0]
                    + ball(
                        dl * (up(dv[j]) + hd * c1t) + dl * dl / 2 * c2 + hd * up(V[j, 1]) + hd * hd / 2 * t2
                    )
                    for j in range(geo.nphi)
                ]
            )
        v = qc = arb(0)
        for a, u, s in zip(*box, geo.s):
            v = v.max(up(pot1(a, u, s)))
            qc = qc.max(quad_const(a, u))
        out.append((v, qc))
    ctx.prec = pr
    return out


# ---- section 5: affine envelope A+Bs of the free wave of the exact arrival data, and the life span of its majorant
def final(old, Z, W):
    """A=sup max(|f|,|u|)+Z ; B=sup sqrt(max(|a|,|b|)^2+b^2)+sup max(|q|,|q+Yq|)+W, b=f_r, a=2f_r+r f_rr"""
    f, q = old
    f1 = chder(f)
    f2 = chder(f1)
    f3 = chder(f2)
    q1 = chder(q)
    q2 = chder(q1)
    n = 3000
    A = B2 = Bq = arb(0)
    cr = [sum((up(t) for t in c), arb(0)) for c in (f1, f2, f3, q1, q2)]
    for j in range(n):
        ph = arb.pi() * (2 * j + 1) / (2 * n)
        bx = arb(ph.mid(), up(arb.pi() / (2 * n)) * arb("1.0001")).cos()
        x0 = bx.mid()
        dx = up(bx - x0)
        s, al, _, be, db = geom(bx)
        F0 = chval(f, arb(x0)) + ball(dx * cr[0])
        F1 = chval(f1, arb(x0)) + ball(dx * cr[1])
        F2 = chval(f2, arb(x0)) + ball(dx * cr[2])
        Q0 = chval(q, arb(x0)) + ball(dx * cr[3])
        Q1 = chval(q1, arb(x0)) + ball(dx * cr[4])
        A = A.max(up(F0)).max(up(F0 + al * F1))
        Bq = Bq.max(up(Q0)).max(up(Q0 + al * Q1))
        y = up(s).sqrt()
        fs = be * F1
        fss = be * be * F2 + be * db * F1
        b = 2 * y * up(fs)
        a = y * up(6 * fs + 4 * s * fss)
        B2 = B2.max(up((a.max(b) ** 2 + b * b).sqrt()))
    return up(A + Z), up(B2 + Bq + W)


def lifespan(
    A, B, n=4000
):  # lower bound for int_A^inf dY/sqrt(B^2+(CUB/2)(Y^4-A^4)); decreasing integrand, last interval omitted
    t = arb(0)
    for j in range(2, n + 1):
        Y1 = A * arb(n) / (j - 1)
        Y0 = A * arb(n) / j
        t += (Y1 - Y0) / (B * B + cub() / 2 * (Y1**4 - A**4)).sqrt()
    return lo_(t)
