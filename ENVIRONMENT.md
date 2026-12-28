# Environment

- Machine of the reference runs: Apple M2, macOS (arm64), one thread.
- CPython 3.14.7 in a virtual environment with python-flint 0.9.0, which reports FLINT 3.6.0 (with Arb).
- Command: `./replay.sh full` in `certificates/`; the driver runs `python3 -B -P -u` (and `-O` when asked).
- Time: about half a minute for `quick`, about nine minutes for `full`.

The driver stops unless python-flint reports 0.9.0 and FLINT 3.6.0. It uses `python3` from the search path.

The research CI (`.github/workflows/verify.yml`) runs on GitHub's `ubuntu-24.04` with CPython 3.14. On every push it checks the digests,
refuses an `assert` statement and runs `./replay.sh quick` on a clean export of the commit. The full replay runs there on request.

Acceptance depends on the exit status and the exact final line. The last printed digits of a ball may differ across platforms.
