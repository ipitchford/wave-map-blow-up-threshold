"""Single changes to isolated copies of the checked functions."""

from contextlib import redirect_stdout
from io import StringIO
from types import ModuleType
from flint import arb, ctx


def changed(module, old, new):
    source = module._checked_source
    if source.count(old) != 1 or old == new:
        raise ValueError("ambiguous control " + old)
    code = source.replace(old, new)
    copy = ModuleType(module.__name__)
    copy.__file__ = module.__file__
    exec(compile(code, module.__file__, "exec"), vars(copy))
    return copy


def reject(label, exception, expected, test):
    try:
        with redirect_stdout(StringIO()):
            test()
    except exception as exc:
        if str(exc) != expected:
            raise RuntimeError(f"{label} failed for the wrong reason ({exc})") from exc
        print("REJECT", label, "|", expected, flush=True)
        return
    raise RuntimeError("false acceptance of " + label)


def ground(f):
    ctx.prec = 128
    for label, old, new, method, reason in [
        ("A1 sign", "-2*h*A-4*g*g*y*y", "-2*h*A+4*g*g*y*y", "exact_jets", "source A1"),
        ("delete 6uR1^2", "+6*u*r*r", "", "exact_jets", "cubic p"),
        ("A2 last term", "-8*g*g*y*y*(1-h)", "", "exact_jets", "source A2"),
        ("Mp off diagonal", "2*A1+(4-2*h)*A", "A1+(4-2*h)*A", "exact_jets", "quadratic p"),
        ("Mq diagonal", "(3-3*h)*A", "(3-2*h)*A", "exact_jets", "quadratic q"),
        ("cubic q", "+3*B*u*u*r", "+2*B*u*u*r", "exact_jets", "cubic q"),
        ("potential 3g^2", "+4*g(g(phi))", "+3*g(g(phi))", "algebra", "flow identity"),
        ("shift in p", "D(l, 3)+shift", "D(l, 3)-shift", "algebra", "flow identity"),
        ("field kernel", "(6-3*y)*m0", "(6-2*y)*m0", "algebra", "field kernel"),
        ("Q 21 to 20", "(21-17*h+4*h*h)*phi[0]", "(20-17*h+4*h*h)*phi[0]", "exact_jets", "gauge q"),
        ("Q 3+h", "(3-h)*chi[0]", "(3+h)*chi[0]", "exact_jets", "gauge q"),
        ("kernel square", "== 13808", "== 13807", "algebra", "exact kernel square check"),
        ("omit diagonal cells", "for j in range(i+1):\n            matrix", "for j in range(i):\n            matrix", "kernel", "diagonal cell coverage"),
        ("S conversion 12", "< 13**2*area", "< 12**2*area", "sobolev", "S conversion"),
        ("dual conversion .55", "arb('0.57')**2*area", "arb('0.55')**2*area", "sobolev", "dual conversion"),
        ("reverse conversion 110", "< 130**2", "< 110**2", "reverse", "reverse energy conversion"),
        ("collar 1/20", "delta = one/40", "delta = one/20", "sobolev", "dilation"),
    ]:
        mod = changed(f, old, new)
        reject("F0 "+label, mod.Rejected, reason, getattr(mod, method))

    for label, kwargs in [("omega .50",dict(rate=arb(1)/2)),
                          ("beta .3",dict(weight=arb(3)/10)), ("64 cells",dict(n=64))]:
        reject("F0 "+label, f.Rejected, "kernel margin", lambda: f.kernel(**kwargs))
    reject("F0 beta .8", f.Rejected, "linear report bound",
           lambda: f.require(f.kernel(weight=arb(4)/5) < arb("7.19"), "linear report bound"))
    f.kernel(rate=arb(46)/100)
    print("PASS F0 omega .46 | kernel margin only")
    for old, new, label, reason in [
        ("ls = one*17/14","ls = one*6/5","Ls 1.20","nonlinear enclosure"),
        ("lg = one*9/1000","lg = one*82/10000","Lg .0082","nonlinear enclosure"),
        ("c = one/200","c = one/100","c .01","nonlinear enclosure"),
        ("cap = one*7/20","cap = one*38/100","radius .38","source report bound"),
    ]:
        mod = changed(f, old, new)
        reject("F0 "+label, mod.Rejected, reason, lambda: mod.source_checks(*mod.bounds()))
    for old, new, label, reason in [
        ("eps = one/80","eps = one/75","radial 1/75","slice size"),
        ("delta = one/40","delta = one/50","collar 1/50","signed bracket"),
    ]:
        mod = changed(f, old, new)
        reject("F0 "+label, mod.Rejected, reason, lambda: mod.data_checks(*mod.entry()))


def positive(b, o, m, tests):
    from base import CertError
    ctx.prec = 256
    tests.capture_tests(b)
    print("PASS exact capture | gauge P=Q=0, profile series, energy 46/15, dual, scale and jets")
    tests.disk_tests(m)
    print("PASS disk | mode, comparison, quadratic, geometric and implicit tails, kernel and derivative")
    tests.orbit_tests(o)
    print("PASS orbit | potential, rate, history, jumps, velocity, residual 3, forced system and transports")
    for module, check, changes in [
        (b, tests.capture_tests, [
            ("P 5-h", "(5 + h) * y * v", "(5 - h) * y * v", "capture P"),
            ("P omit hg", "3 + h + h * g", "3 + h", "capture P"),
            ("Q 11 to 10", "(11 - 3 * h)", "(10 - 3 * h)", "capture Q"),
            ("omit energy cross term", "+ (6 * y * P * Q) / 5", "", "energy integral"),
            ("third profile derivative", "g2 - 3 * F2", "g2 - 2 * F2", "profile series"),
            ("Q 21 to 20", "21 - 17 * h", "20 - 17 * h", "capture Q"),
            ("Q 7 to 6", "(7 + h)", "(6 + h)", "capture Q"),
            ("dual sign", "u - g * f", "u + g * f", "dual integral"),
            ("dual weight", "y**4 * g * (u", "y**3 * g * (u", "dual integral"),
            ("dual trace", "z * field - profile", "field - profile", "dual trace"),
            ("velocity power", "(1, 2, 3, 4, 2, 3, 4)", "(1, 2, 3, 4, 1, 3, 4)", "scale powers"),
            ("third radial chain", "12 * w * v", "8 * w * v", "radial chain rule"),
            ("third mapped chain", "3 * b * b * db * h", "2 * b * b * db * h", "radial chain rule"),
            ("left inward .0002", "0.99353", "0.99373", "scale coverage"),
            ("right inward .0002", "0.99813", "0.99793", "scale coverage"),
        ]),
        (o, tests.orbit_tests, [
            ("half potential", "4 * a * a * sinc", "2 * a * a * sinc", "potential and derivative"),
            ("omit |DV|", "hi(W - V).max(hi(3 * V - W))", "hi(V)", "potential and derivative"),
            ("omit 16P+4U", "(16 * P + 4 * U) * cap", "0", "nonlinear rate"),
            ("half history", "F, m1, m2 = history", "F, m1, m2 = [x/2 for x in history]", "history 0"),
            ("half history W", "L * L * F / 2", "L * L * F / 4", "history 1"),
            ("half history M1", "up(L * m1)", "up(L * m1 / 2)", "history 2"),
            ("half history M2", "up(L * L * m2)", "up(L * L * m2 / 2)", "history 3"),
            ("zero jumps", "up(t)\n        for t in", "arb(0)\n        for t in", "jump 0"),
            ("zero scalar rho", "[a, -2, rho]", "[a, -2, 0]", "scalar forcing Z"),
            ("zero M1 source", "exp() * m + 3 * F * dt", "exp() * m", "M1 source"),
            ("zero M2 source", "exp() * n + h2 * dt", "exp() * n", "M2 source"),
            ("zero gradient residual", "return rho, r2", "return arb(0), r2", "continuous residual witness"),
            ("time derivative 3 to 2", "3 * p[n + 1]", "2 * p[n + 1]", "nonzero residual"),
            ("omit Dp", "ft, f, Y(f, eps)", "ft, f", "induced velocity"),
            ("omit amplitude velocity", "induced(a, at, old)", "induced(a, [arb(0)], old)", "induced velocity"),
            ("velocity scales by L", "scale(L**2, induced", "scale(L, induced", "induced velocity"),
        ]),
        (m, tests.disk_tests, [
            ("weight ratio sign", "lam + 3 + gmin", "lam + 3 - gmin", "weight ratio"),
            ("zero quadratic", "return Q * Dl * Dl * emax", "return arb(0)", "quadratic remainder"),
            ("zero amplitude tail", "X = up(k * X0 / (1 - c))", "X = arb(0)", "amplitude tail"),
            ("zero geometric tail", "return q ** (M + 1) / (1 - q)", "return arb(0)", "geometric tail"),
            ("kernel 4 to 2", "return 4 * U * U * EE", "return 2 * U * U * EE", "kernel coefficient"),
            ("omit initial derivative", "e0Y + 2 * (mass", "0*e0Y + 2 * (mass", "disk derivative"),
            ("omit derivative mass", "mass + G * Ms", "G * Ms", "disk derivative"),
            ("omit derivative convolution", "mass + G * Ms", "mass", "disk derivative"),
            ("omit derivative remainder", "+ NBOX * Q * Dl**2 * emax**2", "", "disk derivative"),
            ("omit derivative residual", "emax**2 + r0", "emax**2", "disk derivative"),
            ("omit derivative increment", "e0Y + 2 * (mass", "e0Y + 0 * (mass", "disk derivative"),
            ("2l+3 to 2l+2", "(2 * l + 3) * Ya", "(2 * l + 2) * Ya", "mode diagonal"),
            ("lower history ceiling", "1.34e-19", "1.30e-19", "history envelope"),
        ]),
    ]:
        for label, old, new, reason in changes:
            mod = changed(module, old, new)
            reject("PLUS "+label, CertError, reason, lambda: check(mod))


def data(m, tests):
    from base import CertError
    from decimal import Decimal, localcontext
    from copy import deepcopy
    d = m.load_data()
    ctx.prec = 480
    grid = m.Grid(200)
    tests.sample_data(m, d, grid)
    print("PASS data | mode and barrier at centre, residual orders 0-11 at x=0")
    with localcontext() as dc:
        dc.prec = 140
        for label, reason in [
            ("a3 digit", "sample residual"), ("a5 times 1+1e-18", "sample residual"),
            ("phase 1.001^n", "mode at centre"), ("zero a2..110", "sample residual"),
            ("zero a1", "mode at centre"), ("opposite branch", "mode at centre"),
            ("barrier 1", "barrier at centre"),
        ]:
            altered = deepcopy(d)
            rows = altered["a"]
            if label == "a3 digit":
                t = rows[3][100]
                rows[3][100] = ("8" if t[0] == "9" else "9") + t[1:]
            elif label == "barrier 1":
                altered["Z"] = ["1"]*201
            else:
                for i, values in enumerate(rows):
                    multiplier = {
                        "a5 times 1+1e-18": Decimal("1.000000000000000001") if i == 5 else 1,
                        "phase 1.001^n": Decimal("1.001")**i,
                        "zero a2..110": int(i < 2),
                        "zero a1": int(i != 1),
                        "opposite branch": (-1)**i,
                    }[label]
                    if multiplier != 1:
                        rows[i] = [str(Decimal(t)*multiplier) for t in values]
            reject("PLUS "+label, CertError, reason, lambda: tests.sample_data(m, altered, grid))


def branch(m, o, b, full):
    from base import CertError
    ctx.prec = 480
    history = [arb(x) for x in ("1.34e-19", "4.02e-19", "9e-16")]
    for offset in ("1e-40", "1e-3"):
        shifted = changed(m, 'lt += arb("1e-3")', 'lt += arb("'+offset+'") + 0')
        reject("PLUS eigenvalue +"+offset, CertError, "no certified eigenvalue in the lam* ball",
               lambda: shifted.certify("badlam"))
    if full:
        for mode, reason in (("sign","plus orientation"), ("coarse","continuous residual"),
                             ("time","signed test")):
            reject("PLUS "+mode, CertError, reason,
                   lambda: b.check(*o.propagate(history, mode), m.parameters()[0]))
