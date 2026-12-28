# Wave-map certificates

The four calculations concern corotational wave maps in a shrinking backward cone. Each component has its own statement of scope.

| Component | Result | Full output |
|---|---|---|
| [Spectrum](spectrum/README.md) | Root counts and a real growing mode between 6.33362532 and 6.33362533 | [Log](spectrum/expected.log) |
| [Ground state](f0/README.md) | Trapping criteria for full data and a direct signed bracket | [Log](f0/expected.log) |
| [Positive orbit](plus/README.md) | Entry at 5.76, with the stable norm below 0.29424 including errors | [Log](plus/expected.log) |
| [Negative orbit](minus/README.md) | Arrival at 1.60, and a comparison solution from there with lifetime at least 1.72507. The vertex is at distance 1 | [Log](minus/expected.log) |

The positive orbit blows up in an earlier cone. The negative orbit is regular at the vertex. The lifetime law for nearby data and the two-sided theorem are stated in [§8 of the positive orbit proof](plus/PLUS.md). The accompanying paper proves the analytic steps, among them the estimates for the linearized evolution. The programs check only the stated finite computations.

## Replay

The recorded environment uses version 3.14.7 of `python3` with the single dependency pinned in [requirements.txt](requirements.txt). The arithmetic package and its underlying library must report 0.9.0 and 3.6.0 respectively. In a clean environment install the dependency once, then choose a mode.

```sh
python3 -m pip install -r requirements.txt
./replay.sh quick
./replay.sh full
```

The driver uses one thread and requires no network access. Quick takes about half a minute and full about nine minutes on a recent laptop. Append `-O` to either command for optimized execution. Success requires a zero exit status and the final line for the requested mode.

* **Quick** checks a spectral subset, all ground-state bounds, exact formulas, manufactured examples, the exact tests of the negative branch and selected negative controls. It ends with `PASS quick | partial checks only | spectrum, f0, plus, minus`. See [quick.log](quick.log).
* **Full** adds the winding counts, the branch controls, the all-orders disk enclosure, 144 steps of error propagation and the final signed bracket on the positive branch, and the disk, 80 steps and arrival test on the negative branch. It ends with `PASS full | spectrum, f0, plus, minus`. See [full.log](full.log).

The [control log](controls.log) lists the additional negative tests and the reason for each rejection. The component logs include the built-in tests of the spectrum, the ground state and the negative branch. A false acceptance, an unexpected diagnostic or an unproved required inequality fails the run. Numerical decisions use the full enclosures before display rounding. These calculations supplement the proofs. They do not mechanically verify the analytic arguments.

[INPUTS.sha256](INPUTS.sha256) binds the computational inputs. The driver checks them before and after replay. [SHA256SUMS](SHA256SUMS) covers the contents of the distribution apart from the checksum list itself. Checksums detect changes relative to a trusted copy.

## Licenses

The [MIT license](LICENSE-MIT) applies to code. Text and data are dedicated under [CC0 1.0](LICENSE-CC0).
