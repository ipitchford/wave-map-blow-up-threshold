"""The negative orbit from theta=-FR*theta_b to the arrival test. On each step psi~=Sum_k p_k(x)(tau-tau_i)^k with p_k
polynomials of degree m in x. Error state (Z,W) >= (e^{-tau}X, e^{-2tau}X_t), section 5."""

import json
import estimates as B
from estimates import *
from disk import ExitState

PIN = "6a43ced0e0faf1266a724c6c72ddc3d34d9be9b8a72e5e1e8b26bd95abad4d72"  # digest of the numbers in the exit record; every run must reproduce them
CFG = ("80", "46", "0.02", "90")
MODES = {
    "": None,
    "badstart": "error bound left the working range at step 21",
    "plus": "error bound left the working range at step 0",
    "early": "small-data test: majorant does not outlive the cone tip",
    "badcoef": "error bound left the working range at step 11",
    "kick": "error bound left the working range at step 21",
    "badlaw": "error bound left the working range at step 0",
}
fl = float


def run(state, mode="", cfg=CFG, log=print):
    need(mode in MODES, "unknown mode")
    need(type(state) is ExitState, "exit state must come from disk.run")
    say = log
    ctx.prec = 300
    o = json.loads(json.dumps(state.rec))
    need(
        digest(o) == PIN, "exit state: digest is not the pinned one"
    )  # private copy, content checked here whatever its origin
    need(o["status"] == "CERTIFIED" and o["FR"] == "0.5" and o["m"] == 200, "exit state header")
    F = arb(o["F"])
    need(F > 0 and F.is_finite(), "source bound")
    side = "plus" if mode == "plus" else "minus"
    c0, ct = [[arb(t) for t in o[side + k]] for k in ("_psi", "_psi_tau")]
    need(len(c0) == len(ct) == 201 and all(t.is_finite() for t in c0 + ct), "exit state arrays")
    m, K, h, M = int(cfg[0]), int(cfg[1]), arb(cfg[2]), int(cfg[3])
    tend = arb("1.20") if mode == "early" else arb("1.60")
    nst = int(fl(tend / h) + 0.5)
    nsub = 4
    need(
        m >= 2 and K >= 2 and M >= K and nst >= 1 and bool(h > 0) and bool(nst * h >= tend - arb("1e-30")),
        "configuration",
    )
    geo = Geo(m)
    g = geo.g
    ctx.cap = M + 1
    old = (
        c0,
        add(ct, c0, Ych(c0)),
    )  # Chebyshev coefficients (balls) of psi~ and q~=psi_tau+psi+Y psi at the exit
    Z, W = B.start_pair(F * (arb("1e13") if mode == "badstart" else 1))
    say(
        "setup: %d steps of %s, m=%d K=%d; start psi~(0)=%s, Z0<=%s"
        % (nst, cfg[2], m, K, chval(c0, arb(-1)).str(12), dup(Z, 3))
    )
    for st in range(nst):
        psv = [chval(old[0], x).mid() for x in g.x]
        qv = [chval(old[1], x).mid() for x in g.x]
        if mode == "kick" and st == 20:
            psv = [t * arb("1.02") for t in psv]
        P, _ = step_poly(g, psv, qv, K)
        if mode == "badcoef" and st == 10:
            P[5] = [t * arb("1.01") for t in P[5]]
        if mode == "badlaw":
            P[2] = [a + arb("1e-3") * b for a, b in zip(P[2], psv)]
        cf = [[t.mid() for t in (g.V2C * col(p)).entries()] for p in P]
        new = (cf[0], add(cf[1], cf[0], Ych(cf[0])))
        J0, J1 = [add(a, scal(-1, b)) for a, b in zip(new, old)]
        j0, j0b = B.data_norms(J0)
        j1, _ = B.data_norms(J1)
        Z, W = B.add_jump(Z, W, j0, j0b, j1)
        rho, mx = B.residual(cf, geo, h, M)
        win = B.potential(cf, geo, h, nsub)
        for v, qc in win:
            z = B.advance(Z, W, v, qc, rho, h / nsub)
            need(z is not None, "error bound left the working range at step %d" % st)
            Z, W = z
        hp = [h**k for k in range(K + 1)]
        end = [
            [sum((cf[n][k] * hp[n] for n in range(K + 1)), arb(0)) for k in range(m + 1)],
            [sum((n * cf[n][k] * hp[n - 1] for n in range(1, K + 1)), arb(0)) for k in range(m + 1)],
        ]
        old = (end[0], add(end[1], end[0], Ych(end[0])))
        if st % 5 == 0 or st == nst - 1 or st < 3:
            say(
                "step %d end tau=%.2f psi~(0)~%.6f  over the step: V1<=%s D(R)<=%s (nodes <=%s) jump<=%s/%s  Z<=%s W<=%s"
                % (
                    st + 1,
                    (st + 1) * fl(h),
                    fl(chval(old[0], arb(-1))),
                    dup(amax([a[0] for a in win]), 5),
                    dup(rho, 3),
                    dup(mx, 2),
                    dup(j0, 2),
                    dup(up(j0b + j1), 2),
                    dup(Z, 3),
                    dup(W, 3),
                )
            )
    A, Bb = B.final(old, Z, W)
    ts = B.lifespan(A, Bb)
    res = dict(
        tau="%.2f" % (nst * fl(h)), Z=dup(Z, 4), W=dup(W, 4), A=dup(A, 6), B=dup(Bb, 6), tstar=ddn(ts, 6)
    )
    say(
        "ARRIVAL tau=%s: free wave of the exact slice <= A+Bs with A<=%s, B<=%s; majorant lives for scaled time >= %s"
        % (res["tau"], res["A"], res["B"], res["tstar"])
    )
    need(ts > arb("1.05"), "small-data test: majorant does not outlive the cone tip")
    need(B.lifespan(arb(res["A"]), arb(res["B"])) > arb("1.05"), "small-data test with the printed bounds")
    need(B.lifespan(arb(res["A"]), arb(res["B"])) >= arb(res["tstar"]), "printed life span")
    return res
