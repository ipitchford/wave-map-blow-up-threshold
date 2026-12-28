"""Sequential replay. Load the exact checked bytes, without result caches."""

from hashlib import sha256
from pathlib import Path
import sys
from types import ModuleType

import flint

ROOT = Path(__file__).resolve().parent
INPUTS = "ed309f1b693377834130841e0c99540a238324ec13380702bbe406ad40511940"


def inputs():
    index = (ROOT / "INPUTS.sha256").read_bytes()
    if sha256(index).hexdigest() != INPUTS:
        raise ValueError("wrong input manifest")
    files = {}
    for line in index.decode().splitlines():
        digest, name = line.split("  ")
        raw = (ROOT / name).read_bytes()
        if sha256(raw).hexdigest() != digest:
            raise ValueError("wrong digest for " + name)
        files[name] = raw
    return files


def load(files, name, path):
    module = ModuleType(name)
    module.__file__ = str(ROOT / path)
    module._checked_source = files[path].decode()
    sys.modules[name] = module
    exec(compile(module._checked_source, path, "exec"), vars(module))
    return module


def main():
    if len(sys.argv) != 2 or sys.argv[1] not in ("quick", "full"):
        raise ValueError("expected quick or full")
    mode = sys.argv[1]
    full = mode == "full"
    if flint.__version__ != "0.9.0" or flint.__FLINT_VERSION__ != "3.6.0":
        raise ValueError("arithmetic version mismatch (require 0.9.0 with 3.6.0)")
    flint.ctx.threads = 1
    files = inputs()
    print("== spectrum ==")
    spectrum = load(files, "spectrum", "spectrum/certificate.py")
    sys.argv = ["certificate.py"] + ([] if full else ["--quick"])
    spectrum.run()
    print("== f0 ==")
    sys.argv = ["check.py"]
    f0 = load(files, "ground", "f0/check.py")
    f0.main()
    print("== controls ==")
    controls = load(files, "controls", "controls.py")
    controls.ground(f0)
    flint.ctx.prec = 480
    for name in ("base", "spec", "bounds", "manifold", "orbit", "bracket", "examples"):
        load(files, name, "plus/"+name+".py")
    import manifold, orbit, bracket, examples
    controls.positive(bracket, orbit, manifold, examples)
    controls.data(manifold, examples)
    controls.branch(manifold, orbit, bracket, full)
    print("PASS controls")
    print("== plus ==")
    if full:
        history, mu = manifold.certify()
        bracket.check(*orbit.propagate(history), mu)
        print("PASS PLUS | positive branch | earlier cone | direct F0 bracket")
    else:
        print("PASS PLUS examples only | disk and propagation omitted")
    print("== minus ==")
    for name in ("shooting", "chebyshev", "estimates", "disk", "propagation", "exact_tests"):
        load(files, name, "minus/"+name+".py")
    load(files, "minus_check", "minus/check.py").main(mode)
    inputs()
    print("PASS full | spectrum, f0, plus, minus" if full else "PASS quick | partial checks only | spectrum, f0, plus, minus")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        sys.exit("FAIL: " + str(exc))
