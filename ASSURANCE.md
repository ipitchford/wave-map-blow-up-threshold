# Assurance

Status: unrefereed research candidate. AI-assisted. Computer-assisted proof. Not peer reviewed. Not formally verified.

## What rests on what

| Step (paper location) | Kind of argument | Machine check in `certificates/` |
|---|---|---|
| Evolution in similarity variables (Section 2) | written proof | none |
| The profile `f₁` (Computation 3.1) | interval Newton inclusion | `spectrum/`; enclosed again by `plus/` and `minus/` |
| Modes with real part above 1 (Lemma 3.2) | written proof, after Bizoń and Donninger–Aichelburg | none |
| Mode count in the rectangle and enclosure of `λ*` (Computation 3.3) | argument principle on enclosed data | `spectrum/`: winding counts, sign change, altered potential |
| Large imaginary part, spectral gap, simplicity (Lemma 3.4, Proposition 3.5) | written proof with interval inequalities | `spectrum/` for the inequalities |
| Unstable orbit, hypersurface, uniform exit (Section 4) | written proof | none |
| Series for the orbit at all orders (Section 5, Appendix A) | written proof with a finite list of inequalities | `minus/`, `plus/` |
| Negative branch past the vertex (Section 6, Appendix B) | written comparison argument; 80 enclosed time steps | `minus/` |
| Region of capture around `f₀` (Section 7) | written proof with interval bounds | `f0/` |
| Positive branch into that region (Section 8, Appendix B) | written error propagation; 144 enclosed time steps | `plus/` |
| Theorem 1.1 from the two orbits (Section 9) | written proof | the interval for the coefficient in (1.6): `plus/` |

The programs use Arb ball arithmetic through python-flint, with exact integer and rational arithmetic. Failed checks raise
an exception; the code has no `assert` statement, so `python -O` removes nothing. The driver binds the programs and the data
by SHA-256 before and after the run.

Controls: deliberately wrong inputs, constants and formulas must be rejected, each for its expected reason
(`certificates/controls.log` and the component logs). They test the programs, not the lemmas.

Not machine-checked: the analytic arguments. Some coordinate and flow identities and the integral kernels of Section 7 are
tested exactly on polynomial examples, which can detect errors but does not prove the identities; their derivations are in
the paper. The proof trusts Arb, python-flint, the interpreter, the hardware and the agreement between the formulas in the
text and in the programs. From the literature it uses a theorem on compact perturbations of semigroups (Glogić 2022, Theorem
B.1) and standard facts listed in Section 10.4.

## Review record

The checks below were AI-assisted adversarial reviews in separate sessions, made without a desired verdict. They are internal checks, not
peer review and not independent human reproduction.

1. **Components.** Each of the four components and the argument that joins them was audited by a reviewer that had not
   written it. The audits found errors in earlier versions, among them a rounding error in a first program for the mode
   count, a residual estimate on the negative branch that treated truncated values as complete ones, and constants rounded the wrong
   way. They were repaired and checked again. The conclusions did not change.
2. **Separate calculations.** The mode count was made by two separately written programs, which agree; one of them is shipped. The
   two orbits were also recomputed by separately written numerical evolutions without error bounds, which agree with the enclosed orbits to
   about ten digits (negative branch) and seven digits (positive branch). These are cross-checks and not part of the proof.
3. **Paper.** Two referee-style reviews of the first draft found no counterexample to Theorem 1.1. One asked for minor corrections. The other asked for a
   major revision: a complete proof of the series bounds at all orders, a corrected residual estimate and more credit to earlier work. A
   further review of the new material found the theorem supported and asked for corrections to the text of
   the two appendices and to the packaging. That last reviewer advised holding the release, because of errors in the text of the appendices, two bounds rounded the wrong way and an
   incomplete archive; it found nothing against the theorem. These points were put right before release. The final corrections were checked against that list by the producer, not by another fresh review.
   The credits to earlier literature that were added after that review were checked by the producer only.
4. **This version.** Version 0.1.1-candidate changes nothing in the mathematics and was not reviewed again.

## Prior art

Searches on 28 December 2026 found no earlier proof of the hypersurface, of either side of the threshold, or of the lifetime law for
`f₁`. They covered arXiv listings, works citing the main sources, GitHub, and Zenodo records through DataCite. A search of limited scope
is not proof of absence, and no priority is claimed. `RESEARCH_GATES.json` lists the strings sent to each service. The search record of version 0.1.0-candidate was incorrect; `PROVENANCE.md` says how.

## Replay

See `REPLAY_RECEIPT.md`. The research CI runs the quick replay on Linux for the tagged commit, and the full replay on request.
