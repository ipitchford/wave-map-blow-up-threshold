"""Negative orbit: exact tests, all-orders disk, 80 propagation steps and arrival test, in one process.

usage: check.py quick|full|extended
  quick     exact tests and wrong versions of the estimates; no orbit is computed
  full      adds the disk, the propagation, and wrong inputs that must be rejected
  extended  adds two altered data sets and two other resolutions
Exit status 0 only if every run ends as required, for the required reason. 1 is a failure, 2 a usage error."""

import copy
import os
import sys

if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flint
import disk
import exact_tests
import propagation
from estimates import CertError, Geo, ctx, need

MODES = ("quick", "full", "extended")
UNSTABLE = [
    (("100", "30", "0.05", "60"), "error bound left the working range at step 0"),
    (("100", "30", "0.025", "60"), "error bound left the working range at step 2"),
    (("2", "2", "1.6", "2"), "sinc ball too wide"),
    (("80", "46", "0.02", "40"), "configuration"),
]
OTHER = [("100", "56", "0.02", "100"), ("80", "36", "0.0125", "70")]


def quiet(*_):
    pass


def reject(label, reason, run):
    try:
        run()
    except CertError as exc:
        need(reason == str(exc), f"{label} failed for the wrong reason ({exc})")
        print("REJECT", label, "|", exc, flush=True)
        return
    raise CertError("false acceptance of " + label)


def certify():
    """The certificate. The exit state is passed in memory."""
    state = disk.run()
    return state, propagation.run(state)


def wrong_inputs(state, extended):
    for mode, reason in disk.MODES.items():
        if mode and (extended or mode == "badlam"):
            reject("disk " + mode, reason, lambda: disk.run(mode, quiet))
    for mode, reason in propagation.MODES.items():
        if mode:
            reject("orbit " + mode, reason, lambda: propagation.run(state, mode, log=quiet))
    reject("disk unknown mode", "unknown mode", lambda: disk.run("typo", quiet))
    reject("orbit unknown mode", "unknown mode", lambda: propagation.run(state, "typo", log=quiet))
    reject(
        "orbit raw record",
        "exit state must come from disk.run",
        lambda: propagation.run(dict(state.rec), log=quiet),
    )
    zero, altered = copy.deepcopy(state), copy.deepcopy(state)
    zero.rec["minus_psi"] = zero.rec["minus_psi_tau"] = ["0"] * 201
    altered.rec["F"] = "1e-30"
    for label, bad in (("zero state", zero), ("altered source bound", altered)):
        bad.rec["sha256"] = disk.digest(bad.rec)
        reject(
            "orbit " + label,
            "exit state: digest is not the pinned one",
            lambda: propagation.run(bad, log=quiet),
        )
    for cfg, reason in UNSTABLE:
        reject("steps " + ",".join(cfg), reason, lambda: propagation.run(state, "", cfg, quiet))


def main(mode):
    need(mode in MODES, "expected quick, full or extended")
    keep = ctx.prec, ctx.cap, ctx.threads
    ctx.threads = 1
    try:
        ctx.prec = 300
        geo = Geo(80)
        exact_tests.run_controls(geo, print)
        print("all", exact_tests.mutations(geo, print), "wrong-version checks rejected", flush=True)
        if mode == "quick":
            print("PASS MINUS examples only | disk and propagation omitted", flush=True)
            return None
        state, result = certify()
        wrong_inputs(state, mode == "extended")
        if mode == "extended":
            for cfg in OTHER:
                other = propagation.run(state, "", cfg, quiet)
                for key in ("A", "B", "tstar"):
                    gap = flint.arb(other[key]) - flint.arb(result[key])
                    need(abs(gap) < flint.arb("2e-4"), "resolutions disagree in " + key)
                print("ACCEPT steps", ",".join(cfg), "|", other, flush=True)
        print("PASS MINUS | negative branch | regular at the vertex", flush=True)
        return result
    finally:
        ctx.prec, ctx.cap, ctx.threads = keep


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in MODES:
        print("usage: check.py quick|full|extended", file=sys.stderr)
        sys.exit(2)
    try:
        if flint.__version__ != "0.9.0" or flint.__FLINT_VERSION__ != "3.6.0":
            raise CertError("arithmetic version mismatch (require 0.9.0 with 3.6.0)")
        main(sys.argv[1])
    except Exception as exc:
        sys.exit(f"FAIL: {exc}")
