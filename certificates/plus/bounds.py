"""Bounds shared by the old and trial frames. All inputs are enclosures."""

from base import arb, need, up


def interpolate(mx, E, K, rad, order=2):
    # root interpolation using a sqrt(2K) norm bound and cosine aliasing
    need(K >= 2 and rad > 1 and mx >= 0 and E >= 0, "interpolation hypotheses")
    q = 1 / rad
    out = []
    for d in range(order + 1):
        ratio = q * (1 + 1 / arb(K)) ** (2 * d)
        need(ratio < 1, "ellipse summation")
        out.append(
            up(K ** (2 * d) * ((arb(2 * K)).sqrt() * mx + 4 * E * q**K / (1 - ratio)))
        )
    return out


def derivatives(P, U, B, E, M, r2):
    # |D^2 H| with |p|<=P, |(1+D)p|<=U, |D^2 p|<=B
    # |d|,|(1+D)d|<=E; M >= |(D+1)(D+3)d|
    a = P + E
    b = U + E
    c = B + M + 11 * E
    v = 4 * a * a
    v1 = 8 * a * b + 2 * v
    v2 = 8 * b * b + 8 * a * (c + 2 * b + a) + 4 * v1 + 4 * v
    return up(v * (M + 11 * E) + 4 * v1 * E + v2 * E + r2)


def row(c):
    return " ".join(t.str(6) for t in c)


def ceilings(values, limits, name):
    for i, (value, limit) in enumerate(zip(values, limits.split(), strict=True)):
        need(0 <= value < arb(limit), name + " item " + str(i+1))
