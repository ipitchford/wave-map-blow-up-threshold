"""F0 certificate. See F0.md for the analytic reductions. No project imports."""
import argparse
import sys
from math import factorial

from flint import arb, arb_mat, arb_poly, arb_series, ctx, fmpq_poly, fmpq_mpoly_ctx

ctx.threads = 1
ctx.prec = 128


class Rejected(Exception):
    pass


def require(truth, why):
    if not truth:
        raise Rejected(why)


def signed_hi(x):
    require(x.is_finite(), "nonfinite signed input")
    return x.upper()


def signed_lo(x):
    require(x.is_finite(), "nonfinite signed input")
    return x.lower()


def mag(x):
    require(x.is_finite(), "nonfinite magnitude input")
    return x.abs_upper()


def show(x):
    return x.str(10)


def unit_cells(n):
    for i in range(n):
        yield arb(2*i+1, 1) / (2*n)


one = arb(1)
omega = 9*one/20
beta = 3*one/5
cap = one*7/20
c = one/200
ls = one*17/14
lg = one*9/1000
delta = one/40
eps = one/80


def kernel(n=256, weight=beta, rate=omega, factor=one):
    # Cell L2 majorants. Lower triangle including the full diagonal cells.
    y = [(one*i/n) for i in range(n+1)]
    col = [(1+s*s)**2 for s in y[1:]]
    matrix = arb_mat(n, n)
    for i in range(n):
        row = 8*factor/((1+y[i]**2)**3*n)
        for j in range(i+1):
            matrix[i, j] = mag(row*col[j])
    require(all(matrix[i, i] > 0 for i in range(n)), "diagonal cell coverage")
    trans = matrix.transpose()
    a = 3*one/2-rate+weight/2
    d = weight*(1-rate)
    cross = weight*(1+weight)
    require(a > 0 and 0 <= weight < 1 and factor > 0, "weight domain")

    def apply(vec):
        q = matrix*vec
        yv = arb_mat([[y[i+1]*vec[i, 0]] for i in range(n)])
        out = trans * (q + cross*yv)
        for i in range(n):
            out[i, 0] += y[i+1]*(cross*q[i, 0]+4*d*d*yv[i, 0])
        return out

    test = arb_mat([[1] for _ in range(n)])
    for _ in range(9):
        test = apply(test)
    output = apply(test)
    bound = arb(0)
    for i in range(n):
        require(test[i, 0] > 0, "nonpositive positive test weight")
        bound = bound.max(signed_hi(output[i, 0] / test[i, 0]))
    require(bound < 4*a*a, "kernel margin")
    return bound


def algebra(wrong_sign=False):
    # Exact, separate polynomial test of the generator and kernel identities.
    y = fmpq_poly([0, 1])
    den = 1+y**2

    def quotient(f, d):
        a, r = divmod(f, d)
        require(r == 0, "nonpolynomial test input")
        return a

    def g(f):
        return quotient(2*f, den)

    def C(f):
        return quotient(f.derivative(), y)

    def D(f, m=0):
        return y*f.derivative()+m*f

    def T7(f):
        return y*D(D(f, 5), 3)

    def local(f, k):
        l = k-g(f)
        shift = y**2*g(l)
        p = D(D(l, 3)+shift, 1)
        q = T7(C(f)+g(f))-y*g(D(l, 3)-shift)
        return p, q

    for i in range(5):
        f = den**6*y**(2*i)
        for phi, w in ((f, 0*y), (0*y, f)):
            chi = D(w, 3)+g(w+phi)
            v = C(phi)+g(phi-w)
            p, q = local(phi, chi)
            require(p == T7(w).derivative() and q == T7(v), "coordinate identity")
            # Original L applied to the pair.
            pt, qt = local(chi-D(phi, 1), phi.derivative().derivative()
                           +4*C(phi)+4*g(g(phi))-D(chi, 2))
            m0, m2, m4 = (quotient((p*y**j).integral(), y**j) for j in (0, 2, 4))
            last = -y**2 if wrong_sign else y**4
            num = 8*(den**2*m0-2*y**2*den*(m0-m2)+last*(m0-2*m2+m4))
            require(num == den**3*T7(4*g(w)), "triangular kernel identity")
            require(pt+D(p, 2) == q.derivative() and
                    den**3*(qt+D(q, 2)-p.derivative()) == num, "flow identity")
            require(num == 8*(m0+2*y**2*m2+y**4*m4), "separable kernel")
            # Integral kernels used in the nonlinear field evaluations.
            m1, m3 = (quotient((q*y**j).integral(), y**j) for j in (1, 3))
            win = (m0-2*m2+m4)/8
            first = ((6-3*y)*m0-6*y*m2+(2*y**4+y)*m4)/24
            first += ((3-3*y**2)*m1-(1+3*y**2-4*y**3)*m3)/12
            prim = ((6-8*y+2*y**4)*p/24 + (1-3*y**2+2*y**3)*q/6).integral()
            total = first+prim(1)-prim
            require(den*phi == 2*(phi(1)+w(1)-total), "field kernel")
            r1 = D(phi)+y**2*g(phi)
            require(den*(r1-(m1-m3)/2) == 2*y*win, "first field derivative")
            left = den**2*(D(r1)-(3*m3-m1)/2)
            right = 2*y*((1-y**2)*win+den*(m2-m4)/2)
            require(left == right, "second field derivative")
    r = fmpq_poly([0, 1])
    u = 1-r**2
    coeff = [r**0, -u, u**2/4]
    hs2 = 16*sum((a*b).integral()(1)/(1+i+j)
                 for i, a in enumerate(coeff) for j, b in enumerate(coeff))
    require(hs2*1575 == 13808 and hs2 < 9, "exact kernel square check")


def gauge_dual():
    # Check a(e) by (3)'s first formula and p(e)=q(e)=0 in ordinary jets.
    dual = arb(0)
    for y in unit_cells(512):
        Y = arb_series([y, 1], prec=4)
        G = 2/(1+Y*Y)
        phi = [G[i]*factorial(i) for i in range(4)]
        chi = [(G*G)[i]*factorial(i) for i in range(3)]
        p, q = coordinates(y, phi, chi)
        require(p.contains(0) and q.contains(0), "gauge jet mismatch")
        dual += y**4*phi[0]*(chi[0]+y*phi[1]+3*phi[0])/512
    require(dual.contains(1) and dual > arb('0.95') and dual < arb('1.05'), "gauge normalization")
    return dual


def check_projection(keep=False):
    # Interval consistency check. The exact unit coefficient is known.
    initial = gauge_dual()
    removed = arb(0) if keep else one
    require(mag(initial-removed)*one.exp() <= (-omega).exp(), "gauge growth at t=1")


def integral(poly):
    return sum((v/(i+1) for i, v in enumerate(poly.coeffs())), arb(0))


# t denotes s/y on the inner triangle, s on the outer triangle.
T = arb_poly([0, 1])
W = (1-T*T)**2 * (one/8)
J = (T-T**3) * (one/2)
Jd = (3*T**3-T) * (one/2)
Pout = (6-8*T+2*T**4)*(one/24)
Qout = (1-3*T*T+2*T**3)*(one/6)


def dual_product(s, a, b, u, v):
    # Upper chords for the eigenvalues of the inverse metric.
    plus = 1-s*(beta/(1+beta))
    minus = 1+s*(beta/(1-beta))
    return ((a+b)*(u+v)*plus+(a-b)*(u-v)*minus)*(one/2)


tail = dual_product(T, Pout, Qout, Pout, Qout).integral()


def gram(y, g, h):
    p = (6-3*y-T**2*(6*y)+T**4*(2*y**4+y))*(one/24)
    q = (T*(3-3*y*y)-T**3*(1+3*y*y-4*y**3))*(one/12)
    f = [-p*g, W*(y*g), (W*(1-h)+T*J)*(y*g)]
    k = [-q*g, J, Jd]
    H = [[None]*3 for _ in range(3)]
    for i in range(3):
        for j in range(i+1):
            H[i][j] = H[j][i] = y*integral(dual_product(T*y, f[i], k[i], f[j], k[j]))
    H[0][0] += g*g*(tail(one)-tail(y))
    return H


def quadratic(H, coeff, shift):
    a, b, d, e = coeff
    z = arb(0)
    mat = ((a,b,d), (b,e,z), (d,z,z))
    prod = [[sum(mat[i][k]*H[k][j] for k in range(3))
             for j in range(3)] for i in range(3)]
    hs2 = sum(prod[i][j]*prod[j][i] for i in range(3) for j in range(3))
    cross2 = sum(prod[0][i]*mat[i][0] for i in range(3))
    return mag(hs2).sqrt() + 2*shift*mag(cross2).sqrt() + shift**2*mag(a)


def matrices(y, g, h, j):
    A = 2*g*g*(1-y*y)
    A1 = -2*h*A-4*g*g*y*y
    A2 = -2*j*A-2*h*A1-8*g*g*y*y*(1-h)
    mp = (A2+(4-3*h)*A1+(3-7*h+2*h*h-j)*A,
          2*A1+(4-2*h)*A, A, 2*A)
    mq = (A1+(3-3*h)*A, A, 0, 0)
    return A, A1, A2, mp, mq


def cubic(h, j, B, B1, B2, u, r, d, absolute):
    # Identity map for signed algebra, magnitude for the triangle bound.
    p = ((B2+absolute(4-5*h)*B1+absolute(3-11*h+6*h*h-2*j)*B)*u**3
         + 3*(2*B1+absolute(4-4*h)*B)*u*u*r + B*(3*u*u*d+6*u*r*r))
    q = (B1+absolute(3-4*h)*B)*u**3+3*B*u*u*r
    return p, q


def phase(y, g, h, j, radius, u, r, d, absolute):
    V = 2*y*(absolute(g)+radius*(absolute(1-h)*u+r))
    Z = 2*y*(absolute(g*(1-h))+radius*(absolute((1-h)**2-j)*u+absolute(2-h)*r+d))
    return V, Z


def exact_jets():
    # Polynomial ring in free ordinary jets modulo (1+y^2)g=2.
    ring = fmpq_mpoly_ctx.get(("y", "g", "u", "v", "w", "B", "C", "E"))
    y, g, u, v, w, B, C, E = ring.gens()
    relation = (1+y*y)*g-2
    h, j = y*y*g, y*y*g*g
    def diff(f):
        return (f.derivative(0)-y*g*g*f.derivative(1)+v*f.derivative(2)
                +w*f.derivative(3)+C*f.derivative(5)+E*f.derivative(6))

    def same(expr, label):
        require(expr % relation == 0, label)

    def jets(f, n):
        out = [f]
        for _ in range(n):
            out.append(diff(out[-1]))
        return out

    zero = 0*y
    f, k = jets(g, 3), jets(g*g, 2)
    p, q = jet_rows(y, g, f, k)
    same(p, "gauge p")
    same(q, "gauge q")
    same(k[0]-y*f[1]-2*g, "gauge generator field")
    same(y*f[2]+4*f[1]+4*y*g**3-y*y*k[1]-3*y*k[0], "gauge generator velocity")
    primitive = y**5*g**2
    same(y**4*g*(k[0]+y*f[1]+3*g)-diff(primitive), "gauge primitive")
    require(primitive(1,1,0,0,0,0,0,0)-primitive(0,2,0,0,0,0,0,0)==1,
            "gauge endpoints")
    same(y**4*g*(k[0]-g*f[0]), "gauge dual integrand")

    D = lambda f: y*diff(f)
    identity = lambda a: a
    A, A1, A2, mp, mq = matrices(y, g, h, j)
    same(A-2*g**2*(1-y**2), "source A")
    same(A1-D(A), "source A1")
    same(A2-D(D(A)), "source A2")
    r = D(u)+h*u
    d = D(r)
    def form(row):
        a, b, c2, e = row
        return a*u*u+2*b*u*r+2*c2*u*d+e*r*r

    def compare(N, P, Q, name):
        p, q = jet_rows(y, g, [zero]*4, jets(N, 2))
        same(p-P, name+" p")
        same(q+y*g*Q, name+" q")

    compare(A*u**2, form(mp), form(mq), "quadratic")
    pc, qc = cubic(h, j, B, D(B), D(D(B)), u, r, d, identity)
    compare(B*u**3, pc, qc, "cubic")
    V, Z = phase(y, g, h, j, 1, u, r, d, identity)
    same(V-2*(y*g+D(y*u)), "phase first")
    same(Z-2*D(y*g+D(y*u)), "phase second")


def source(y):
    g = 2/(1+y*y)
    h = y*y*g
    j = h*g
    H = gram(y, g, h)
    shift = c*mag(g)
    u, r, d = (mag(H[i][i]).sqrt() for i in range(3))
    u += shift
    A, _, _, mp, mq = matrices(y, g, h, j)
    p = quadratic(H, mp, shift)
    q = mag(y*g)*quadratic(H, mq, shift)
    Y = mag(y)
    V, Z = phase(Y, g, h, j, cap, u, r, d, mag)
    B = 4*one/3
    pc, qc = cubic(h, j, B, B*V, B*(V*V+Z), u, r, d, mag)
    p += cap*pc
    q += cap*mag(y*g)*qc
    return p*p+q*q+2*beta*Y*p*q, mag(y**4*g)*(mag(A)+cap*B*u)*u*u, u


def bounds(n=4096):
    ss, gg, peak = arb(0), arb(0), arb(0)
    for y in unit_cells(n):
        s2, gauge, u = source(y)
        ss += s2/n
        gg += gauge/n
        peak = peak.max(u)
    return signed_hi(ss.sqrt()), signed_hi(gg), signed_hi(peak)


def coordinates(y, phi, chi):
    # Ordinary radial jets of each component. Regular at y=0.
    return jet_rows(y, 2/(1+y*y), phi, chi)


def jet_rows(y, g, phi, chi):
    h = y*y*g
    j = g*h
    p = (y*y*chi[2]+(5+h)*y*chi[1]+(3+h+j)*chi[0]
         -g*(y*y*phi[2]+(5-h)*y*phi[1]+3*(1-h)*phi[0]))
    q = (y*y*phi[3]+(7+h)*y*phi[2]+(8+h*(11-3*h))*phi[1]
         +y*g*((21-17*h+4*h*h)*phi[0]-y*chi[1]-(3-h)*chi[0]))
    return p, q


def profile_curvature(y, z):
    Y = arb_series([y, 1], prec=4)
    u = Y*Y
    G = 2/(1+u*z**2)
    first = -u*z*G**2
    second = G**2 - 2*u*z**2*G**3
    return coordinates(y, [first[i]*factorial(i) for i in range(4)],
                       [second[i]*factorial(i) for i in range(3)])


def entry(n=1024, slices=16):
    # Vary z throughout its interval, including both ends.
    r = 1+delta
    error2, gauge_error = arb(0), r
    curv2 = arb(0)
    slope = 2/(1+arb(1, delta)**2)
    bands = [1-delta+2*delta*x for x in unit_cells(slices)]
    for y in unit_cells(n):
        g = 2/(1+y*y)
        Y = mag(y)
        combined = arb(0)
        second = arb(0)
        for i, size in enumerate((r, r**3*Y, r**3, r**4, r**2, r**4*Y, r**4)):
            unit = [arb(int(i == k)) for k in range(7)]
            p, q = coordinates(y, unit[:4], unit[4:])
            combined += mag(p+beta*y*q)*size
            second += mag(q)*size
        error2 += (combined**2+mag(1-(beta*y)**2)*second**2)/n
        gauge_error += mag(y**4*g)* (r**2+mag(g)*r)/n
        bound = arb(0)
        s = arb(1, delta)
        G = 2/(1+y*y*s**2)
        slope += y**4*g*G*(s*G-g)/n
        for z in bands:
            p, q = profile_curvature(y, z)
            bound = bound.max(mag(p)**2+mag(q)**2+2*beta*Y*mag(p)*mag(q))
        curv2 += bound/n
    return signed_hi(error2.sqrt()), signed_hi(gauge_error), signed_hi(curv2.sqrt()), signed_lo(slope)


def sobolev(n=1024):
    area = 8*arb.pi()**2/3
    integrals = [arb(0) for _ in range(4)]
    for y in unit_cells(n):
        g = 2/(1+y*y)
        h = y*y*g
        coeffs = [3*g*(1-h), 3+h+h*g, y*g*(21-17*h+4*h*h), y*g*(3-h)]
        require(mag(coeffs[2]) < 12, "field coefficient")
        for i, coeff in enumerate(coeffs):
            integrals[i] += mag(coeff)**2/n
    for integral2, ceiling in zip(integrals, ("3.7", "4.1", "9.6", "1.9")):
        require(integral2 < arb(ceiling)**2, "zeroth order coefficient")
    tr = arb("2.3")
    require((tr**2-5)*tr**2 > one/2, "trace")
    fp = (one*7/36).sqrt()+2/(3*(one*12).sqrt())
    require(fp < arb('0.64') and fp+1/(one*12).sqrt() < arb('0.93'), "radial derivatives")
    require(2/(one*3).sqrt()+22/(one*12).sqrt()+arb("3.7")*tr < 17 and
            1+8*arb("0.93")+16*arb("0.64")+arb("9.6")*tr+24/(one*12).sqrt() < 48, "first component")
    require(1+6*one/2+arb("4.1")*tr+5 < 19 and
            one/2+arb("1.9")*tr+3 < 8, "second component")
    require(17**2+48**2+19**2+8**2+2*beta*(17*48+19*8) < 13**2*area, "S conversion")
    require(4*one/5*(10+one/3) < arb('0.57')**2*area, "dual conversion")
    require(1/(1-delta)**3 < arb('1.04')**2, "dilation")


def reverse():
    # Recompute all product rule bounds without rounding the intermediate sums.
    unit = (1/(1-beta)).sqrt()
    w = [unit/(arb("0.5")*arb("2.5")*arb("4.5")),
         unit/(arb("2.5")*arb("4.5")), unit/arb("4.5"), unit]
    z = [unit/(arb("1.5")*arb("3.5")), unit/arb("3.5"), unit]
    field = arb("0.34")
    f = [z[0]+w[0]+field]
    f.append(z[1]+w[0]+field+w[1]+f[0])
    f.append(z[2]+w[0]+field+2*(w[1]+f[0])+w[2]+f[0]+f[1])
    chi = [w[1]+5*w[0]+2*field, w[2]+5*w[1]+w[0]+field+2*f[0],
           w[3]+5*w[2]+2*(w[1]+f[0])+2*(w[0]+field)+2*(f[0]+f[1])]
    limits = ["0.29","0.15","0.36","1.6","0.31","0.46","1.6","0.94","2.2","8","2.3","3.7","13.3"]
    for a, b in zip(w+z+f+chi, limits, strict=True):
        require(a < arb(b), "reverse derivative bound")
    u, v, w2, k, l, r = map(arb, limits[-6:])
    square = (field**2+3*u**2+3*(v**2+4*u**2)+(w2+v)**2+12*(v+u)**2
              + k**2+6*l**2+(r+l)**2)
    require(square*8*arb.pi()**2/3 < 130**2, "reverse energy conversion")



def test_tube(radius):
    require(ls*radius < omega, "stable face")
    require(lg*radius < c, "gauge faces")


def test_bracket(stable, left_upper, right_lower):
    require(stable < cap, "slice size")
    require(left_upper < -c*cap and right_lower > c*cap, "signed bracket")


def data_checks(error, dual, curvature, slope):
    require(error < arb('27') and dual < arb('1.58'), "radial conversion")
    require(curvature < 20 and slope > arb('0.95'), "time comparison")
    cost = 10*delta**2
    drift = arb('0.95')*delta
    for name, size, uncertainty in (
            ("radial", arb('27')*eps, arb('1.58')*eps),
            ("intrinsic", 13*arb('1.04')/40, arb('0.57')*arb('1.04')/40)):
        right = drift-uncertainty
        test_bracket(size+cost, -right, right)
        print(name, "S ceiling", show(size+cost), "signed gaps at least", show(right-c*cap))


def check_magnitude(x, claimed):
    require(claimed >= 0 and mag(x) <= claimed, "absolute bound")


def false_gauge_slope():
    # Take the exact profile in the first row and add unit velocity in the second.
    # Use an interval calculation of ell directly to avoid any slope premise.
    z = 1-delta
    y1 = 2*(z.atan()-one.atan())
    value = y1
    for y in unit_cells(512):
        g = 2/(1+y*y)
        chi = z*z*(2/(1+z*z*y*y)+1)-g
        # 2*(atan(z*y)-atan(y))/y, by mean value.
        phi = -delta*2/(1+(arb(1-delta/2, delta/2)*y)**2)
        value += y**4*g*(chi-g*phi)/512
    require(value > 0, "velocity witness enclosure")
    test_bracket(arb(0), signed_hi(value), one)


def controls():
    return {
        "gauge": ("gauge growth at t=1", lambda: check_projection(keep=True)),
        "sign": ("triangular kernel identity", lambda: algebra(wrong_sign=True)),
        "kernel": ("kernel margin", lambda: kernel(factor=one*102/100)),
        "absolute": ("absolute bound", lambda: check_magnitude(arb(-5, 1), one*5)),
        "radius": ("stable face", lambda: test_tube(one*41/100)),
        "velocity": ("signed bracket", false_gauge_slope),
        "zero": ("signed bracket", lambda: test_bracket(arb(0), arb(0), arb(0))),
    }


def source_checks(s, gauge, peak):
    require(s < ls and gauge < lg and peak < arb('0.34'), "nonlinear enclosure")
    require(s < arb("1.21") and gauge < arb("0.0083") and peak < arb("0.323"), "source report bound")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--negative", choices=list(controls()))
    opt = parser.parse_args()
    require(ctx.threads == 1 and ctx.prec >= 128, "arithmetic configuration")
    bad = controls()
    if opt.negative:
        reason, run = bad[opt.negative]
        try:
            run()
        except Rejected as exc:
            if str(exc) == reason:
                raise
            print("wrong rejection:", exc, file=sys.stderr)
            sys.exit(2)
        print("unexpected acceptance", file=sys.stderr)
        sys.exit(2)
    exact_jets()
    print("exact gauge, quadratic and cubic source jets and phase derivatives OK")
    algebra()
    check_projection()
    k2 = kernel()
    unweighted = kernel(weight=arb(0), rate=3*one/10)
    require(k2 < arb("7.19") and unweighted < arb("5.71"), "linear report bound")
    print("exact polynomial tests 10, HS^2=13808/1575, gauge normalization OK")
    print("operator 256 weighted, plain ceilings", show(k2), show(unweighted), "M=1 omega=9/20")
    s, gauge, peak = bounds()
    source_checks(s, gauge, peak)
    print("source 4096 stable, gauge, field ceilings", show(s), show(gauge), show(peak))
    test_tube(cap)
    require(6*one*(-3*one).exp() < 3*one/10, "pointwise contraction")
    print("tube b=7/20 c=1/200 stable and gauge margins", show(omega-ls*cap), show(c-lg*cap))
    entry_bounds = entry()
    print("slice 1024 x 16 error, dual, curvature ceilings, signed slope floor",
          *(show(x) for x in entry_bounds))
    sobolev()
    reverse()
    print("intrinsic S<=13E, |a|<=0.57E, E<=130 norm*, stable M<=1690")
    data_checks(*entry_bounds)
    for name, (reason, run) in bad.items():
        try:
            run()
        except Rejected as exc:
            require(str(exc) == reason, "wrong rejection for "+name)
            print("rejected", name, "-", exc)
        else:
            raise Rejected("false acceptance of "+name)
    print("PASS F0 | radial 1/80 | intrinsic 1/40 | collar 1/40")


if __name__ == "__main__":
    try:
        main()
    except Rejected as exc:
        print("FAIL:", exc, file=sys.stderr)
        sys.exit(1)
