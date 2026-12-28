"""Direct ground state test via two cosine interpolations with rigorous tails."""

from orbit import (
    arb,
    acb,
    ctx,
    need,
    ball,
    e,
    ellnorm,
    hi,
    up,
    lo_,
    l1,
    chval,
    chder,
    nodesT,
    row,
    say,
)


def analytic_budget(c, k):
    # Both sets of integration arguments are covered by this rectangle in w=zy.
    r = arb(1)
    for i in range(-4, 72):
        for j in range(16):
            w = acb(arb(2 * i + 1, 1) / 128, arb(2 * j + 1, 1) / 128)
            x = 2 * (1 + e) * w * w / (e + w * w) - 1
            d = (x * x - 1).sqrt()
            r = r.max(up(x + d)).max(up(x - d))
    # complex circle circles |dw|=1/50 inside the rectangle, for ordinary jets.
    H = up(ellnorm(c, r).max(ellnorm(k, r)))
    # |z|<1.05, |y|<1.05. Bounds detailed in PLUS.
    B = up(arb("2e6") * (1 + H))
    return up((1000 * B) ** 2 * 4)


def weights(n):
    cs = [(arb.pi() * i / (2 * n)).cos() for i in range(4 * n)]
    for j in range(n):
        m = 2 * j + 1
        yield (
            (1 + cs[m]) / 2,
            (
                1
                + sum(
                    (2 * cs[(m * i) % (4 * n)] / (1 - i * i) for i in range(2, n, 2)),
                    arb(0),
                )
            )
            / n,
        )


def jets(a, j):
    out = [a]
    for _ in range(j):
        out.append(chder(out[-1]))
    return out


def data(c, k, w, e=e):
    t = (1 + e) * w * w / (e + w * w)
    x = 2 * t - 1
    b = 2 * (1 + e - t) ** 2 / (e * (1 + e))
    db = -2 * (1 + e - t) / (e * (1 + e))
    ddb = 1 / (e * (1 + e))
    f, a, h, d = [chval(p, x) for p in c]
    u = b * a
    v = b * b * h + b * db * a
    r = b**3 * d + 3 * b * b * db * h + (b * db**2 + b * b * ddb) * a
    q, l, m = [chval(p, x) for p in k]
    return (
        f,
        2 * w * u,
        2 * u + 4 * w * w * v,
        12 * w * v + 8 * w**3 * r,
        q,
        2 * w * b * l,
        2 * b * l + 4 * w * w * (b * b * m + b * db * l),
    )


def at_node(y):
    F = 2 * y.atan() / y
    return profile_jets(y, F)


def profile_jets(y, F):
    g = 2 / (1 + y * y)
    g1 = -y * g * g
    g2 = -g * g + 2 * y * y * g**3
    F1 = (g - F) / y
    F2 = (g1 - 2 * F1) / y
    F3 = (g2 - 3 * F2) / y
    h = y * y * g
    return (F, F1, F2, F3, g, g1, g2), h, g


def capture(y, h, g, jet):
    f, a, b, d, u, v, t = jet
    P = (
        y * y * t
        + (5 + h) * y * v
        + (3 + h + h * g) * u
        - g * (y * y * b + (5 - h) * y * a + 3 * (1 - h) * f)
    )
    Q = (
        y * y * d
        + (7 + h) * y * b
        + (8 + h * (11 - 3 * h)) * a
        + y * g * ((21 - 17 * h + 4 * h * h) * f - y * v - (3 - h) * u)
    )
    return P, Q


def density(y, P, Q):
    return P * P + Q * Q + (6 * y * P * Q) / 5


def dual_density(y, g, f, u):
    return y**4 * g * (u - g * f)


def dual_trace(z, field, profile):
    return z * field - profile


def scaled(z, jet, base):
    powers = [z**j for j in (1, 2, 3, 4, 2, 3, 4)]
    return [p*l-q for p, l, q in zip(powers, jet, base, strict=True)]


def direct(terminal, zm, zp):
    ctx.prec = 256
    need(0 < zm and zm < zp and zp <= 1, "direct bracket domain")
    nr, nz = 270, 30
    ry = arb("1.5")
    rz = arb(32)
    mid = (zp + zm) / 2
    span = (zp - zm) / 2
    need(span < arb("0.0025") and mid > arb("0.99"), "bracket ellipse")
    E = analytic_budget(*terminal)
    erry = up(4 * E * ry ** (-nr) / (1 - 1 / ry))
    errz = up(4 * E * rz ** (-nz) / (1 - 1 / rz))
    say("density ceiling and interpolation errors", row([E, erry, errz]))
    need(erry < arb("1e-24") and errz < arb("1e-24"), "quadrature tails")
    table = [(y, w, *at_node(y)) for y, w in weights(nr)]
    c, k = jets(terminal[0], 3), jets(terminal[1], 2)

    def values(z):
        S = A = arb(0)
        for y, w, base, h, g in table:
            jet = scaled(z, data(c, k, z*y), base)
            P, Q = capture(y, h, g, jet)
            S += w * density(y, P, Q)
            A += w * dual_density(y, g, jet[0], jet[4])
        a = dual_trace(z, data(c, k, z)[0], arb.pi() / 2)
        return S + ball(erry), a + A + ball(erry)

    coeff = [arb(0)] * nz
    for x, T in nodesT(nz, nz - 1):
        S, _ = values(mid + span * x)
        for j, t in enumerate(T):
            coeff[j] += (1 if j == 0 else 2) * S * t / nz
    S = up((hi(coeff[0]) + l1(coeff[1:]) + errz).sqrt())
    a, b = values(zm)[1], values(zp)[1]
    say("approximate S upper, signed gauges", row([S, a, b]))
    return S, a, b


def endpoints():
    return arb("0.99353"), arb("0.99813")


def lifetime(L, clock, zm, zp, mu):
    from manifold import amplitude
    bd = amplitude()
    need(mu > 0 and bd > 1 and 0 < L < 1 and 0 < zm < zp <= 1, "lifetime domain")
    ratios = [L * (1 + (z - 1) * (-clock).exp()) for z in (zm, zp)]
    factors = [(1-k) * bd**(-1/mu) for k in reversed(ratios)]
    need(arb("0.14730299677") < ratios[0] < ratios[1] < arb("0.14730513199"),
         "lifetime ratio enclosure")
    need(arb("0.63895162") < factors[0] < factors[1] < arb("0.63895323"),
         "lifetime coefficient enclosure")
    say("departure b_d", bd.str(18), "mu", mu.str(54))
    say("lifetime ratios from departure", *(x.str(17) for x in ratios))
    say("coefficient endpoints in increasing order", *(x.str(17) for x in factors))
    say("0.63895162 < (1-kappa) b_d^(-1/mu) < 0.63895323")


def check(L, clock, pair, state, mu):
    zm, zp = endpoints()
    S, a, b = direct(pair, zm, zp)
    m, n = state[2:]
    dS = up(
        (arb(8) / 5 * ((4 * m + 4 * n / 3) ** 2 + (21 * m + 4 * n / 3) ** 2)).sqrt()
    )
    da = up(3 * m / 5 + 2 * n / 15)
    S = up(S + dS)
    a = a + ball(da)
    b = b + ball(da)
    say("added S and gauge errors", row([dS, da]))
    say("final S upper, signed gauges", *(x.str(13) for x in (S, a, b)))
    need(S < arb(7) / 20, "stable test")
    need(a < -arb(7) / 4000 and b > arb(7) / 4000, "signed test")
    need(dS < arb("3.32e-6") and da < arb("1.50e-7"), "entry allowances")
    need(S < arb(".29424") and a < arb("-.001949") and b > arb(".002398"),
         "reported entry bounds")
    say("S < 0.29424, left < -0.001949, right > 0.002398")
    lifetime(L, clock, zm, zp, mu)
