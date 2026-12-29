# The first excited self-similar wave map as a local threshold

Release name: `wave-map-blow-up-threshold` · version 0.1.1-candidate · author: Anonymous (Evidence Press) ·
doi:[10.5281/zenodo.25756595](https://doi.org/10.5281/zenodo.25756595) (all versions:
doi:[10.5281/zenodo.25704853](https://doi.org/10.5281/zenodo.25704853)) · unrefereed: **not peer reviewed**.

A wave map is a wave whose values lie on a curved surface, here the three-dimensional sphere. Such a wave can focus on
a point and become singular in finite time. For corotational maps from `(3+1)`-dimensional Minkowski space the
simplest collapse follows a fixed profile, `f₀(y) = 2 arctan y`, and it is stable. A second collapse, with profile `f₁`,
is balanced on an edge: it has one genuine unstable direction. Simulations by Bizoń, Chmaj and Tabor and by Liebling,
Hirschmann and Isenberg (both 2000) suggested that `f₁` sits on the borderline between collapse and no collapse. This
release proves a local form of that picture.

## What this release proves

**Theorem 1.1.** Take corotational initial data close to those of `f₁`, in `H⁴ × H³` on a ball slightly larger than the
base of the backward light cone of the singular point. There are `C¹` functions `T(v)` and `a(v)` of the perturbation
`v`, with `T(0) = 1` and `a(0) = 0`, such that:

1. if `a(v) = 0`, the solution blows up at `(T(v), 0)` with profile `f₁`. These data form a `C¹` hypersurface;
2. if `a(v) > 0`, it blows up earlier, at a unique central blow-up time, with the stable profile `f₀`. The time gained is
   `T(v) − T̂(v) = c(v) a(v)^(1/λ*) T(v)`, with `0.63895162 < c(v) < 0.63895323`. Here `λ* ≈ 6.3336` is the growth rate
   of the instability, `c` is continuous, and it has a limit as `v → 0` on this side;
3. if `a(v) < 0`, the solution is regular in a neighbourhood of `(T(v), 0)`, the point where `f₁` would have become
   singular. If the data are smooth, so is the solution in the backward cone of a slightly later point.

Both sides are open and nonempty, and the data of `f₁` lie in the closure of each. The function `a` and the coefficient
`c` depend on the normalisation of the unstable mode fixed in the paper.

The proof is computer-assisted. Interval arithmetic encloses `f₁`, its growth rate, and both branches of its unstable
manifold until one branch enters an explicit region of capture around `f₀` and the other satisfies an explicit test for
regularity. Written arguments carry this from the two orbits to every nearby solution.

## What it does not claim

- Nothing global: the size of the neighbourhood is not estimated, and the threshold pictures seen in simulations concern
  large sets of data.
- No dispersion, scattering or global existence for `a(v) < 0`. Later collapse is not excluded.
- Nothing outside the stated light cones.
- No uniqueness of `f₁` among profiles with one crossing. It is unique only in the small box specified in the paper.
- Nothing about maps that are not corotational.
- Nothing about gravitational collapse. Wave maps are a simpler model that has been studied with that comparison in mind.
- Nothing is formally verified.

Credit for what was known: the threshold picture and the numerical growth rate are due to Bizoń, Chmaj and Tabor and to
Liebling, Hirschmann and Isenberg; the count of modes above the gauge mode is due to Bizoń and to Donninger and Aichelburg.
Section 1.3 of the paper gives the full account.

## Assurance

The work is AI-assisted: the proof, the paper and the programs were developed with AI systems. It was checked by AI-assisted
adversarial review, not by peer review. The reviews found errors in earlier drafts, which were repaired before release.
**Not peer reviewed; not formally verified.** Details: [ASSURANCE.md](ASSURANCE.md).

## Checking the computation

The programs need Python 3.14 and python-flint 0.9.0 (with FLINT 3.6.0). In a clean virtual environment:

```
cd certificates
python3 -m pip install -r requirements.txt
./replay.sh quick
./replay.sh full
```

`quick` takes about half a minute and checks only part of the computation. `full` takes about nine minutes on a recent
laptop, uses one thread and needs no network. Append `-O` for optimised execution. Success is exit status 0 together with
the final line `PASS full | spectrum, f0, plus, minus` (or `PASS quick | partial checks only | spectrum, f0, plus, minus`).
The four components and their results are described in [certificates/README.md](certificates/README.md).

## Contents

| Path | What it is |
|---|---|
| `wavemap.pdf` | The paper (29 pages) |
| `wavemap.tex`, `refs.bib`, `wavemap.bbl` | LaTeX source, bibliography and the generated bibliography file |
| `certificates/` | The programs, their input data, notes, reference logs and controls, in four components: `spectrum/`, `f0/`, `plus/`, `minus/` |
| `ASSURANCE.md` | What rests on what, the review record, and what is not checked |
| `CLAIMS.json` | The claims, their scope and what is not claimed, in machine-readable form |
| `PROVENANCE.md` | How the files were made; digests and the one change made at publication |
| `RESEARCH_GATES.json` | Comparison with earlier work, sources read, and limitations (machine-readable) |
| `ENVIRONMENT.md`, `REPLAY_RECEIPT.md` | Reference environment and replays before release |
| `AI_INDEX.md` | Guide for machine readers |
| `LICENSE`, `certificates/LICENSE-MIT`, `licences/FONTS.txt` | Licences |
| `CITATION.cff`, `.zenodo.json` | Citation and archive metadata |
| `.github/workflows/verify.yml` | Research CI: digests and the quick replay on Linux (the full replay on request) |
| `SHA256SUMS` | SHA-256 checksums of every other file |

The paper calls the programs "the accompanying archive". That is the directory `certificates/`.

## Change since version 0.1.0-candidate

Version 0.1.0-candidate (doi:[10.5281/zenodo.25704856](https://doi.org/10.5281/zenodo.25704856)) contains an incorrect search record. Its file `RESEARCH_GATES.json` listed four strings as search queries that were descriptions of topics, written when the file was compiled. They were not strings sent to a search service, and the file named the same set of services against each of them. The file also said that abstracts were searched up to 28 December; the newest arXiv listing was that of 25 December.

In this version the file lists the strings as they were sent, each with its service and time. It also says that the sources in its reading list were read in part. `ASSURANCE.md` now reports the advice of the last reviewer, and says that the credits to earlier literature added after that review were checked by the producer only.

The theorems, the proofs and the programs are unchanged. Every file in `certificates/` is identical to version 0.1.0-candidate, and the text of the paper differs only in the date, the version and the DOI.

## Licences

The paper, the notes, the documentation, the data and the metadata are dedicated to the public domain under CC0-1.0
(`LICENSE`). The programs in `certificates/` are under the MIT License (`certificates/LICENSE-MIT`). The fonts embedded in
the PDF keep their own licences (`licences/FONTS.txt`). Cited works keep their own rights.

## Citation

Anonymous (2026). *The first excited self-similar wave map as a local threshold.* Evidence Press, version 0.1.1-candidate
(unrefereed). Zenodo. doi:[10.5281/zenodo.25756595](https://doi.org/10.5281/zenodo.25756595).
Repository: https://github.com/ipitchford/wave-map-blow-up-threshold. Page: https://evidencepress.org/releases/wave-map-blow-up-threshold/.
