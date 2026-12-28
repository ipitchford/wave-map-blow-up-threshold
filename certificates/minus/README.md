# Negative orbit past the vertex

The [proof](MINUS.md) follows the negative branch from the one-turn profile to the vertex of its cone and shows that it stays regular there. The calculation recomputes [these bounds](expected.log) from the [nodal data](../plus/sources/series.json) shared with the positive branch.

| Quantity | Certified bound |
|---|---:|
| Source of the error equation for all earlier times | \(F\le6.8733\cdot10^{-17}\) |
| Time from departure to arrival | 80 steps of 0.02, ending at 1.60 |
| All-orders disk | trial radius \(2.662\cdot10^{-24}\), returned less than \(1.332\cdot10^{-24}\) |
| Error at arrival | \(Z\le4.01\cdot10^{-7}\) |
| Free wave of the arrival slice | \(A\le0.229073,\ B\le0.325857\) |
| Lifetime of the comparison solution | \(\ge1.72507\), against 1 needed |

Theorem A uses the growth bound for the linearized evolution listed in §6, which the accompanying paper proves. The programs do not check it. There is no claim about global existence or dispersion.

## Reproduction

Run the [common driver](../README.md) in full mode to reproduce [expected.log](expected.log). The same calculation can be run alone. Use the interpreter and the pinned dependency of the main instructions, and from the directory that contains `minus/` and `plus/` run

```sh
python3 -B -P -u minus/check.py quick
python3 -B -P -u minus/check.py full
python3 -B -P -u minus/check.py extended
```

| Mode | Content | Time | Output |
|---|---|---:|---|
| quick | ten exact tests and 29 checks of wrong versions, no orbit | 5 s | [last part](../quick.log) |
| full | adds the disk, the propagation, the arrival test and wrong inputs | 4 min | [expected.log](expected.log) |
| extended | adds two altered data sets and two other resolutions | 11 min | [extended.log](extended.log) |

Times are approximate, for one thread on a recent laptop. `-O` changes neither the checks nor the output. The exit status is 0 only if every run ends as required, for the required reason. A failure gives 1 and a usage error 2. Success ends with `PASS MINUS | negative branch | regular at the vertex` in full and extended mode. The common [INPUTS.sha256](../INPUTS.sha256) lists the digests of the programs and the data.

## Files

1. [shooting.py](shooting.py) encloses the profile and the mode. [chebyshev.py](chebyshev.py) supplies polynomial arithmetic and bounds on an interval from values on nodes and on an ellipse.
2. [estimates.py](estimates.py) holds the constants and bounds that carry the propagation proof, as named functions.
3. [disk.py](disk.py) bounds all coefficient errors, their first derivatives and the source \(F\). It reads the data once and checks their digest.
4. [propagation.py](propagation.py) propagates the pair \((Z,W)\) and evaluates the arrival test. Its input is the state made by `disk.py` in the same process, accepted only with the digest fixed in the program. No intermediate file is read.
5. [exact_tests.py](exact_tests.py) compares the functions of `estimates.py` with exact solutions, and requires wrong versions of them to fail.
6. [check.py](check.py) runs the three modes.

In the programs and logs `Y` is the operator \(D=y\partial_y\) of the proof, `D(R)` is \(J(R)\), `lam*` is \(\mu\) and `theta_b` is \(b_0\).
