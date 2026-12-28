"""Algebra and manufactured examples for the actual enclosure functions."""

from math import factorial
from flint import arb, arb_mat, arb_series, ctx, fmpq as Q, fmpq_poly, fmpq_series, fmpq_mpoly_ctx
from base import need, up


def close(actual, expected, label):
    # Compare the returned upper endpoint in both directions.
    need(up(actual-expected) < arb("1e-45"), label)


def capture_tests(b):
    y, g = fmpq_mpoly_ctx.get(("y", "g")).gens()
    def diff(f):
        return f.derivative(0) - y*g**2*f.derivative(1)

    f1 = diff(g)
    f2 = diff(f1)
    k1 = diff(g*g)
    jet = g, f1, f2, diff(f2), g*g, k1, diff(k1)
    P, R = b.capture(y, y*y*g, g, jet)
    for p, name in ((P, "capture P"), (R, "capture Q")):
        need(p % ((1+y*y)*g-2) == 0, name)

    left, right = b.endpoints()
    need(left < arb(".993531") and right > arb(".998129"), "scale coverage")

    # Compare coefficients obtained by integrating g and dividing by y+t.
    # Two integration constants span the affine dependence on F(y).
    for y in (Q(1, 3), Q(3, 5)):
        Y = fmpq_series([y, 1], prec=6)
        G = 2/(1+Y**2)
        for c in (0, 1):
            F = (c+G.integral())/Y
            actual, h, g = b.profile_jets(y, F[0])
            expected = [A[i]*factorial(i) for A, n in ((F,4), (G,3)) for i in range(n)]
            need(list(actual) == expected and g == G[0] and h == 2-g, "profile series")

    y = fmpq_poly([0, 1])
    value = b.density(y, 1+y, 2*y-1).integral()(1)
    need(value == Q(46, 15), "energy integral")
    # Both terms of the scalar functional contribute nonzero values.
    need(b.dual_density(Q(1,2), Q(8,5), Q(5), Q(3)) == -Q(1,2), "dual integral")
    need(b.dual_trace(Q(1,2), Q(5), Q(3)) == -Q(1,2), "dual trace")
    need(b.scaled(Q(1,2), [1]*7, [0]*7) ==
         [Q(1,i) for i in (2,4,8,16,4,8,16)], "scale powers")
    # T_3(x)=4x^3-3x and T_2(x)=2x^2-1, composed before differentiation.
    w, e = Q(2,5), Q(3,4)
    W = fmpq_series([w,1], prec=5)
    X = 2*(1+e)*W**2/(e+W**2)-1
    a = [[Q(t) for t in row] for row in ((0,0,0,1),(3,0,6),(0,24),(24,))]
    k = [[Q(t) for t in row] for row in ((0,0,1),(0,4),(4,))]
    expected = [A[i]*factorial(i) for A,n in ((4*X**3-3*X,4),(2*X**2-1,3)) for i in range(n)]
    need(list(b.data(a,k,w,e)) == expected, "radial chain rule")


def disk_tests(m):
    close(m.diagonal(arb(4), 2, 3, 5, 7), 91, "mode diagonal")
    close(m.comparison(2, arb(6), -4, 1), arb(1)/101, "weight ratio")
    close(m.remainder(arb(3), 2, 5), 60, "quadratic remainder")
    close(m.geometric_tail(arb(1)/2, 3), arb(1)/8, "geometric tail")
    # X = (6/2 + 2(3+X) + 7*1)/4, hence X=8, B_tail=32.
    X, B, contraction = m.amplitude_tail(arb(1)/4, arb(6), 2, 2, 3, 7, 1)
    for x, target in zip((X, B, contraction), (8, 32, arb(1)/2), strict=True):
        close(x, target, "amplitude tail")
    # At y=0 the derivative of 4p^3/3 on p=1+2t is 4+16t+16t^2.
    H = m.kernel_series(arb_series([1,2], prec=4), arb_series([1], prec=4))
    for i, v in enumerate((4,16,16,0)):
        close(H[i], v, "kernel coefficient")
    # Initial derivative 1, mass 2, convolution 12, remainder 40, residual 7.
    close(m.derivative_cost(arb(1), 2, 3, 4, 5, 2, 1, 2, 7), 123, "disk derivative")
    close(m.amplitude(), arb("6.219648637197268"), "departure amplitude")
    m.history_check([arb(x) for x in ("1.33e-19","4e-19","8.9e-16")])


def orbit_tests(o):
    # p=2, U=3 at y=0 gives V=16, DV=16. U=1 reverses DV.
    for u in (3,1):
        close(o.potential_bound(arb(0), arb(2), arb(u)), 32, "potential and derivative")
    close(o.scalar_rate(arb(7), 2, 3, arb(3)), 199, "nonlinear rate")
    history = o.scaled_history(arb(1)/2, [arb(8),arb(6),arb(20)])
    for i, (x,t) in enumerate(zip(history,(2,1,3,5), strict=True)):
        close(x, t, "history "+str(i))
    # Compose the jet polynomials with (14/3)s/(1-4s/3), s=2t+t^2.
    # Ordinary field derivatives are 1,56/3,3416/9,251440/27.
    # Velocity derivatives are 5,56,8680/9.
    rows = o.jump(list(map(arb,(1,2,3,4))),list(map(arb,(5,6,7))))
    for i,(x,t) in enumerate(zip(rows,("59/3","4469/9","4922/9","361213/27"),strict=True)):
        close(x, arb(t), "jump "+str(i))
    # f=x, f_t=3, eps=3/4. At x=0, Df=10/7.
    a,q = o.pullback([arb(0),arb(1)], [arb(3)], arb(1)/2, arb(3)/4)
    close(o.chval(a,arb(1)), arb(1)/2, "field scaling")
    close(o.chval(q,arb(0)), arb(31)/28, "induced velocity")
    # For p(t,x)=t at t=0 all spatial terms and the sine remainder vanish.
    r = o.residual_coefficient(0,[0,arb(1),0],[0,0],0,1,2,3,4,5)
    close(r, 3, "nonzero residual")
    # Apply the entire continuous residual procedure to p=t.
    cf = [[arb(j),arb(0),arb(0)] for j in (0,1,0)]
    rho, r2 = o.Mesh(2).defects(cf, arb("0.01"))
    need(rho >= 3 and r2 > 0, "continuous residual witness")
    transport_test(o)


def transport_test(o):
    # Zero initial data. Fix a=2 and exp(-3 dt)=1/2 so that
    # Z''+3 Z'=rho has an elementary solution; W=Z+Z'.
    E = arb(1)/100000
    dt = arb(2).log()/3
    v = 2-44*E-20*E**2/3
    state,_ = o.advance([arb(0)]*4, arb_mat([[1,0],[0,1]]),
                        (v,arb(2),arb(3),arb(4)), (E,arb(7)),dt)
    Z = E*(dt/3-arb(1)/18)
    close(state[0], Z, "scalar forcing Z")
    close(state[1], Z+E/6, "scalar forcing W")
    # F=3E. Substitute P=2, U=3, B=4, E=10^-5, M=9E dt
    # in the expanded second derivative polynomial.
    close(state[2], 9*E*dt, "M1 source")
    M = 9*E*dt
    H = (7 + 16*M + (1144+32*M)*E + (1184+12*M)*E**2 + 308*E**3)
    close(state[3], (H+33*E)*dt, "M2 source")


def sample_data(m, d, grid):
    """Necessary release checks on the numbers themselves, independent of digests."""
    ctx.prec = 480
    ctx.cap = 12
    a = [[arb(x).mid() for x in v] for v in d["a"][:12]]
    need(up(a[1][-1]-1) < arb("1e-36"), "mode at centre")
    g = grid
    z = [arb(x).mid() for x in d["Z"]]
    # The supersolution at zero has D=0, Delta_5 Z=10 dx/ds Z_x.
    dz = (g.Dv*m.col(z))[200,0]
    mu, radius = m.parameters()
    mu += m.ball(radius)
    need(((mu+1)*(mu+2)-4*a[0][-1]**2)*z[-1]-10*m.geom(arb(-1))[3]*dz > 0,
         "barrier at centre")
    # x=0 is the middle interpolation node. Use the spatial differentiation
    # matrices directly and take a local amplitude series with unit radius.
    s, alpha, da, beta, db = m.geom(arb(0))
    u = arb_mat(a).transpose()
    v = g.Dv*u
    w = g.Dv*v
    P = arb_series([u[100,i] for i in range(12)], prec=12)
    N = (2*s.sqrt()*P-(2*s.sqrt()*P).sin())/(s*s.sqrt())
    for n in range(12):
        l = n*mu
        dx, dxx = v[100,n], w[100,n]
        lap = 4*s*(beta**2*dxx+beta*db*dx)+10*beta*dx
        r = alpha**2*dxx+alpha*(da+2*l+3)*dx+(l+1)*(l+2)*P[n]-lap-N[n]
        need(up(r) < arb("1e-28"), "sample residual")
