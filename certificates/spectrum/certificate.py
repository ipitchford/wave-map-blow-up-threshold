"""Spectrum. Validated radial series, virial cutoff and argument principle.
Run as documented in README.md. No project imports or cached numerical inputs.
"""
import argparse
import sys
from fractions import Fraction as Q
from flint import arb as R, acb as C, arb_poly, ctx

ctx.threads = 1
ctx.prec = 352


class Rejected(Exception):
    """A required mathematical inequality was not established."""


def need(ok, label):
    if not ok:
        raise Rejected(label)


def upper(x):
    """Signed upper endpoint, including on the negative half-line."""
    need(isinstance(x, R) and x.is_finite(), "invalid signed endpoint")
    return x.upper()


def mag(x):
    """Absolute upper bound for real or complex balls."""
    need(x.is_finite(), "invalid magnitude")
    return abs(x).upper()


def bound(x):
    """Round a quantity already proved nonnegative upwards."""
    need(x >= 0, "invalid nonnegative bound")
    return upper(x)


def noise(r, complex_=False):
    a = R(0, bound(r))
    return C(a, a) if complex_ else a


def rat(x):
    return R(x.numerator) / x.denominator


def say(*words):
    print(*words, flush=True)


def reject(label, expected, check):
    try:
        check()
    except Rejected as err:
        if str(err) != expected:
            raise
        say("control rejected:", label, "-", err)
        return
    raise Rejected("control wrongly accepted: " + label)


def grid(right):
    if right:
        return [Q(0), Q(1, 4), Q(5, 16), Q(3, 8), Q(7, 16), Q(1, 2)]
    return [Q(0)] + [Q(j, 4 * 2**k) for k in range(6, 1, -1)
                     for j in range(4, 8)] + [Q(1, 2)]


def norm(a, radius, start=0):
    # Truncated l1 norm. Nested evaluation through index zero, even if start > 0.
    need(radius > 0, "norm radius")
    val = R(0)
    for j in reversed(range(len(a))):
        val = val * radius + (mag(a[j]) if j >= start else 0)
    return bound(val)


def tails(total, N, step, radius):
    need(radius > 0 and step > 0 and step < radius, "patch ratio")
    ratio = bound(step / radius)
    need(ratio * (N + 1) < N, "decreasing derivative weights")
    value = bound(total * ratio**N)
    return value, bound(N * value / step)


def evaluate(a, h, errors):
    val = a[-1]
    der = val * 0
    for c in reversed(a[:-1]):
        der, val = der * h + val, val * h + c
    complex_ = isinstance(val, C)
    return (val + noise(errors[0], complex_), der + noise(errors[1], complex_))


def geom(c, sign, N):
    """Coefficients of 1/(c+sign*z)."""
    need(c > 0, "geometric denominator")
    a = [1 / c]
    for _ in range(1, N):
        a.append(-sign * a[-1] / c)
    return arb_poly(a)


class Patch:
    # z increases with t on the left, with q on the right.
    def __init__(self, right, lo, hi, N):
        self.right, self.lo, self.hi, self.N = right, lo, hi, N
        self.s = s = -1 if right else 1
        self.h = rat(hi - lo)
        self.r = r = self.h * 9 / 4
        self.t = t = rat(1-lo if right else lo)
        self.q = q = 1 - t
        need(self.h.is_exact() and t.is_exact() and self.h > 0, "dyadic patch")
        self.kind = k = (1 if right else 2) if lo == 0 else 0
        T, U = arb_poly([t, s]), arb_poly([q, -s])
        # P f'' + J f' = sin(2f)
        self.P, self.J = T*T*U, 2*s*T*U
        # A=z^2/P, profile B=-2s*z/t, mode B=lambda*s*z/q
        need((k == 2 or t > r) and (k == 1 or q > r), "radial disk")
        it = geom(t, s, N) if k != 2 else arb_poly([1])
        iq = geom(q, -s, N) if k != 1 else arb_poly([1])
        self.A = (it*it*iq).left_shift(2-k).truncate(N)
        self.an = bound(r**(2-k) / ((t-r)**2 if k != 2 else 1)
                        / (q-r if k != 1 else 1))
        self.bp = R(2) if k == 2 else bound(2*r/(t-r))
        self.bm = R(1) if k == 1 else bound(r/(q-r))

    def profile(self, initial):
        N, k, P, J = self.N, self.kind, self.P, self.J
        a = list(initial)
        sn, cs = (2*a[0]).sin_cos() if not k else (R(0), R(1 if k == 2 else -1))
        sine, cosine = [sn], [cs]
        da = [R(0)]
        for n in range(1, N):
            # sine[n] without the term 2*cosine[0]*a[n]
            low = sum((da[j]*cosine[n-j] for j in range(1, n)), R(0))/n
            if n >= 2:
                m = n - 2 + k
                rhs = low if k == 2 else sine[m]
                diag = P[k]*(n*(n-1))
                if k > 0:
                    diag += J[k-1]*n
                if k == 2:
                    diag -= 2*cs
                for i in range(max(1, m-1), n):
                    rhs -= (P[m-i+2]*(i-1) + J[m-i+1])*i*a[i]
                need(diag > 0, "profile recurrence")
                a.append(rhs / diag)
            da.append(2*n*a[n])
            sine.append(low + 2*cs*a[n])
            cosine.append(-sum(da[j]*sine[n-j] for j in range(1, n+1))/n)
        self.f, self.W = a, [2*c for c in cosine]
        slack = R(1)/8
        H = bound(norm(a, self.r, 1) + slack)
        E = bound((2*H).exp())
        need((self.an*E/N + self.bp*H)/(N-1) < slack, "profile invariant ball")
        self.wn = 2*E
        self.linear_factor(self.wn, self.bp)
        self.err = tails(slack, N, self.h, self.r)
        return evaluate(a, self.h, self.err)

    def linear_factor(self, w, b):
        need(w >= 0 and b >= 0, "negative norm")
        factor = bound((self.an*w/self.N + b)/(self.N-1))
        need(factor < R(1)/2, "linear contraction")
        return factor

    def variation(self, initial):
        # Same P,J, with sin(2f) replaced by 2*cos(2f)*variation.
        N, k, P, J = self.N, self.kind, self.P, self.J
        a = list(initial)
        for n in range(2, N):
            m = n-2+k
            rhs = sum((a[j]*self.W[m-j] for j in range(min(n, m+1))), R(0))
            diag = P[k]*(n*(n-1))
            if k > 0:
                diag += J[k-1]*n
            if k == 2:
                diag -= self.W[0]
            for i in range(max(1, m-1), n):
                rhs -= (P[m-i+2]*(i-1) + J[m-i+1])*i*a[i]
            need(diag > 0, "variation recurrence")
            a.append(rhs / diag)
        return evaluate(a, self.h, tails(norm(a, self.r), N, self.h, self.r))


def shoot(slopes, N, jac=False):
    sides, ends, derivs = [], [], []
    for right in (False, True):
        y = (R.pi()/2, 2*slopes[1]) if right else (R(0), slopes[0]/2)
        dy = (R(0), R(2) if right else R(1)/2)
        patches = []
        mesh = grid(right)
        need(mesh[0] == 0 and mesh[-1] == Q(1, 2), "profile coverage")
        for a, b in zip(mesh, mesh[1:]):
            p = Patch(right, a, b, N)
            y = p.profile(y)
            if jac:
                dy = p.variation(dy)
            patches.append(p)
        sides.append(patches)
        ends.append(y)
        derivs.append(dy)
    (u, du), (v, dv) = ends
    (a, c), (b, d) = derivs
    return (u-v, du+dv), (a, -b, c, d), sides


def inclusion(center, radius, N):
    (f, g), _, _ = shoot(center, N)
    box = [x + noise(radius) for x in center]
    _, (a, b, c, d), _ = shoot(box, N, True)
    det = a*d-b*c
    need(det.is_finite() and not det.contains(0), "singular matching derivative matrix")
    step = ((b*g-d*f)/det, (c*f-a*g)/det)
    need(all(mag(x) < radius for x in step), "interval map inclusion")
    image = [x+y for x, y in zip(center, step)]
    need(all(x.contains_interior(y) for x, y in zip(box, image)), "interval map image")
    return image, det, step


def shooting():
    ctx.prec = 352
    center = [R(x).mid() for x in (
        "21.757414181878378833697277654894146984718725360974624",
        "0.305664411406801704432259612604392122956512305607113")]
    first, _, _ = inclusion(center, R("1e-48"), 222)
    center = [x.mid() for x in first]
    rad = R("1e-55")
    image, det, step = inclusion(center, rad, 222)
    say("interval map radius 1e-55, det", det.str(16), "correction <",
        bound(mag(step[0])+mag(step[1])).str(5))
    for name, x in zip(("f'(0)", "-f'(1)"), image):
        say(name, x.str(60))
    return image


def tubes(sides):
    """Closed real subintervals in each local variable, including BOTH joins."""
    low, high = R("0.2963"), R("0.2968")
    Q0 = (-R("0.7")).exp()
    vmax, cells, turns = R(0), 0, 0
    for patches in sides:
        for p in patches:
            poly = arb_poly(p.f)
            deriv = poly.derivative()
            def cover(l, r, depth):
                nonlocal cells, turns, vmax
                need(depth <= 24, "tube subdivision")
                z = l.union(r)
                t, q = p.t+p.s*z, p.q-p.s*z
                y = t/(2-t)
                f = poly(z)+noise(p.err[0])
                ft = p.s*(deriv(z)+noise(p.err[1]))
                turning = y > low and y < high and f > R.pi()/2
                ok = (ft > 0 or ft < 0 or turning) and f < R.pi()
                if not (y < low or y > high):
                    ok = ok and f > R.pi()/2
                if not (y > low):
                    ok = ok and ft > 0
                if not (y < high):
                    ok = ok and ft < 0
                v = R(0)
                if not (q < Q0):
                    # f >= 0 follows from the proved signs and f(0)=0.
                    if not (ft > 0 and f < R.pi()/4):
                        if t > 0:
                            x = -q.log()/2
                            sn, cs = (2*f).sin_cos()
                            v = 16*q*(cs*(1-x/y)-x*sn*2*q*ft)/t**2
                            ok = ok and v < R("17.742")
                        else:
                            ok = False
                if not (q > Q0):
                    if p.kind == 1:
                        # MVT on the whole first cone patch, checked below
                        ok = ok and p.h < R(1)/2
                    else:
                        ok = ok and (f-R.pi()/2)**2 < q*(2-q)
                if ok:
                    cells += 1
                    turns += int(turning)
                    vmax = vmax.max(upper(v))
                    return
                mid = (l+r)/2
                cover(l, mid, depth+1)
                cover(mid, r, depth+1)
            if p.kind == 1:
                # q<=1/4, |f-pi/2|<=2q implies the exterior bound
                need(p.h == R(1)/4 and
                     mag(deriv(R(0).union(p.h))+noise(p.err[1])) < 2,
                     "cone slope")
            cover(R(0), p.h, 0)
    need(vmax < R("17.742") and turns > 0, "node/virial coverage")
    say("profile cells", cells, "one turn in (0.2963,0.2968), 2V+xV' < 18",
        "cell maximum bound", vmax.str(9))


def cutoff(B=18):
    x = R(7)/20
    q, A = (-2*x).exp(), R(33)/32
    c, G = R(2)/B, R(2)/5
    # S(p)=(2-p+c+G)/(1-p)^2 = 1/(1-p) + (1+c+G)/(1-p)^2
    log = -(1-q).log()
    I = log + (1+c+G)*q/(1-q)
    J = log-q + (1+c+G)*(q/(1-q)-log)
    more = q*(2-q+c+G)/(1-q)**2/31
    gain = 2*(J/q+I+more)/B
    need(gain < G, "exterior bootstrap")
    den = 1-q*(c+G)
    need(den > 0, "exterior denominator")
    d = (2*q*c + 4*q*(I+more))/den
    need(d > 0 and d < B, "flux interval")
    lhs = 2 - (2*A**2+18)/B**2
    def rhs(sigma):
        need(sigma > 0, "positive flux")
        return 2*A/sigma*(x*(sigma**2+1+((A+d)**2+2/x**2)/B**2)+d/B**2)
    left, right = rhs(1-d/B), rhs(1+d/B)
    need(lhs > left and lhs > right, "virial contradiction")
    say("cutoff", B, "gain, denominator, d, lhs, rhs endpoints",
        *(a.str(9) for a in (gain, den, d, lhs, left, right)))


class Mode:
    """D(D-1)F=U F + lambda b D F, D=z d/dz. U=A W."""
    def __init__(self, p, altered):
        self.p = p
        n = p.N
        if altered:
            need(2-p.t > p.r, "control potential disk")
            y = arb_poly([p.t, p.s])*geom(2-p.t, -p.s, n)
            w = 2 - R(35)/4*y*y
            wn = 2 + R(35)/4*((p.t+p.r)/(2-p.t-p.r))**2
        else:
            w = arb_poly(p.W)
            wn = p.wn
        self.factor = p.linear_factor(wn, 26*p.bm)
        U = (p.A*w).truncate(n)
        self.u = [U[i] for i in range(n)]
        self.abs_u = [mag(x) for x in self.u]
        if p.kind == 2:
            need(self.u[0].contains(2), "origin potential")
        else:
            need(self.u[0].is_zero(), "nonzero U constant")
        if p.kind != 1:
            self.ratio = p.s/p.q

    @staticmethod
    def cone(u, lam):
        # F_n = H_n * product_{j=n}^5 (lambda+j) / 120, n=0,...,6.
        H = [lam*0+1]
        for n in range(1, 7):
            product = lam*0+1
            val = lam*0
            for i in reversed(range(n)):
                val += u[n-i]*H[i]*product
                if i:
                    product *= lam+i-1
            H.append(val/n)
        for n in range(6):
            for j in range(n, 6):
                H[n] *= lam+j
        return [v/120 for v in H]

    def advance(self, incoming, lam, major):
        p = self.p
        k, N = p.kind, p.N
        u = self.abs_u if major else self.u
        zero = lam*0
        if k == 1:
            a = self.cone(u, lam)
            for n in range(7, N):
                diag = n*(n-6) if major else n*(n-1+lam)
                rhs = sum((u[n-j]*a[j] for j in range(n)), zero)
                a.append(rhs / diag)
        else:
            a = [zero, zero, zero+1] if k == 2 else list(incoming)
            b = zero
            ratio = mag(self.ratio) if major else self.ratio
            for n in range(len(a), N):
                b = ratio*(b+(n-1)*a[-1])
                rhs = sum((u[n-j]*a[j] for j in range(n)), lam*b)
                a.append(rhs/(n*(n-1) - (2 if k == 2 else 0)))
        # factor < 1/2, so omitted norm <= prefix norm
        errors = tails(norm(a, p.r), N, p.h, p.r)
        if major:
            v, d = evaluate(a, p.h, (R(0), R(0)))
            return bound(v+errors[0]), bound(d+errors[1])
        return evaluate(a, p.h, errors)


class Determinant:
    def __init__(self, sides, altered=False):
        self.mode = [[Mode(p, altered) for p in side] for side in sides]
        self.name = "altered" if altered else "physical"
        self.M = bound(self(R(26), True))
        self.cache = {}
        say(self.name, "ellipse M", self.M.str(7))

    def __call__(self, lam, major=False):
        if not major:
            need(lam.real > -5 and mag(lam) < 26, "lambda domain")
        ends = []
        for side in self.mode:
            state = None
            for patch in side:
                state = patch.advance(state, lam, major)
            ends.append(state)
        (f, df), (g, dg) = ends
        w = df*g + f*dg  # cone derivative is in q
        need(w.is_finite(), "determinant")
        return w if major else -w



NCH = 192


def point(vertex):
    x, y = vertex
    v = C(rat(x), rat(y))
    need(v.real.is_exact() and v.imag.is_exact(), "nondyadic vertex")
    return v


def interpolation(W, start, finish):
    a, b = point(start), point(finish)
    mid, half = (a+b)/2, (a-b)/2
    rho = R(5)/3
    big, little = (rho+1/rho)/2, (rho-1/rho)/2
    need(mid.real-big*mag(half.real)-little*mag(half.imag) > -5
         and mag(mid)+big*mag(half) < 26, "interpolation ellipse")
    need(mid+half == a and mid-half == b, "contour join")
    N = NCH
    samples = []
    for j in range(N+1):
        if j == 0 or j == N:
            key = start if j == 0 else finish
            if key not in W.cache:
                W.cache[key] = W(point(key))
            val = W.cache[key]
        else:
            val = W(mid+half*(R(j)/N).cos_pi())
        samples.append(val)
    dft = C.dft(samples + samples[-2:0:-1])
    coeff = [dft[k]/(2*N if k in (0, N) else N) for k in range(N+1)]
    err = bound(4*W.M/((rho-1)*rho**N))
    need(err < R("1e-16"), "interpolation error")
    return coeff, err


def edge(W, a, b):
    """Enclose the true argument increment along a whole edge, in units of pi."""
    if (a, b) in W.cache:
        return W.cache[a, b]
    coeff, err = interpolation(W, a, b)
    remainder = bound(sum(mag(v)*k**4 for k, v in enumerate(coeff))/24)
    count = 0
    def cover(l, r, A, B, depth):
        nonlocal count
        need(depth <= 30, "angular cover")
        t = (l+r)/2
        h = (r-l)*R.pi()/2
        v, d1, d2, d3 = coeff[0], C(0), C(0), C(0)
        for k, ck in enumerate(coeff[1:], 1):
            sn, cs = (k*t).sin_cos_pi()
            u, d = ck*cs, -k*ck*sn
            v += u
            d1 += d
            d2 -= k*k*u
            d3 -= k*k*d
        # At exact theta=pi*t the interpolant lies in v. Use its exact
        # (unknown) value as the centre of the zero-free sector.
        dist = err + h*(mag(d1)+h*(mag(d2)/2+h*(mag(d3)/6+h*remainder)))
        if dist < abs(v)/2:
            prod = B*A.conjugate()
            if prod.real > 0:
                count += 1
                return prod.arg()
        middle = v+noise(err, True)
        return (cover(l, t, A, middle, depth+1)
                + cover(t, r, middle, B, depth+1))
    inc = cover(R(0), R(1), W.cache[a], W.cache[b], 0)/R.pi()
    need(inc.is_finite(), "argument increment")
    W.cache[a, b] = inc
    W.cache[b, a] = -inc
    say("edge", *(str(x) for x in a), "to", *(str(x) for x in b),
        "error", err.str(5), "pieces", count, "arg/pi", inc.str(14))
    return inc


def check_count(total, target):
    need(total.is_finite() and total.contains(target)
         and mag(total-target) < R(1)/4, "wrong winding")


def rectangle(W, lo, hi, expected):
    path = [(hi, 0), (hi, 18), (lo, 18), (lo, 0)]
    winding = sum(edge(W, a, b) for a, b in zip(path, path[1:]))
    check_count(winding, expected)
    say(W.name, "rectangle", str(lo), str(hi), "+/-18", winding.str(16),
        "count", expected)
    return winding


def gauge(w):
    need(w.is_finite() and w.contains(0), "missing gauge")


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--negative", choices=["norm", "slope", "cutoff", "gauge", "count"],
                        help="submit a false claim to a live check, expect exit 1")
    parser.add_argument("--quick", action="store_true")
    options = parser.parse_args()
    fault = options.negative
    say("threads", ctx.threads, "interpolation degree", NCH)
    need(ctx.threads == 1, "thread budget")
    need(upper(R(-2)) == -2 and mag(R(-2)) == 2, "endpoint distinction")
    if fault == "norm":
        bound(R(-1))
        raise RuntimeError("signed norm accepted")
    reject("signed bound as norm", "invalid nonnegative bound", lambda: bound(R(-1)))
    image = shooting()
    def wrong_slope():
        return inclusion([image[0].mid()+R("0.001"), image[1].mid()], R("1e-30"), 150)
    if fault == "slope":
        wrong_slope()
        raise RuntimeError("shifted slope accepted")
    reject("shifted slope", "interval map inclusion", wrong_slope)
    ctx.prec = 208
    (f, g), _, sides = shoot(image, 100)
    need(f.is_finite() and g.is_finite() and f.contains(0) and g.contains(0),
         "spectral profile mismatch")
    tubes(sides)
    cutoff()
    if fault == "cutoff":
        cutoff(17)
        raise RuntimeError("weaker cutoff test accepted")
    reject("cutoff B=17", "exterior bootstrap", lambda: cutoff(17))
    if fault in ("gauge", "count"):
        alt = Determinant(sides, True)
        if fault == "gauge":
            gauge(alt(R(1)))
        else:
            rectangle(alt, 0, 7, 2)
        raise RuntimeError("false altered-potential claim accepted")
    W = Determinant(sides)
    w0, w1, lo, hi = [W(R(x)) for x in (0, 1, "6.33362532", "6.33362533")]
    say("W(0), W(1), W(6.33362532), W(6.33362533)",
        *(x.str(14) for x in (w0, w1, lo, hi)))
    need(w0 < 0 and lo > 0 and hi < 0, "root bracket")
    gauge(w1)
    if options.quick:
        say("PASS spectrum samples and cutoff | winding counts omitted")
        return
    rectangle(W, 0, Q(5, 4), 1)
    rectangle(W, 0, 7, 2)
    rectangle(W, Q(-1, 32), 7, 2)
    alt = Determinant(sides, True)
    one, root = alt(R(1)), alt(R(3)/2)
    say("altered W(1), W(3/2)", one.str(14), root.str(14))
    need(root.is_finite() and root.contains(0) and one > 0, "control roots")
    reject("altered potential retains gauge", "missing gauge", lambda: gauge(one))
    total = rectangle(alt, 0, 7, 1)
    reject("altered potential retains count 2", "wrong winding", lambda: check_count(total, 2))
    say("PASS: physical counts 1 2 2, 6.33362532 < lambda* < 6.33362533, altered count 1")


if __name__ == "__main__":
    try:
        run()
    except Rejected as exc:
        sys.exit("FAIL: " + str(exc))
