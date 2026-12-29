# Guide to the package

This package contains the paper *The first excited self-similar wave map as a local threshold* ([`wavemap.pdf`](wavemap.pdf), 29 pages; source
[`wavemap.tex`](wavemap.tex)) and the interval-arithmetic programs of its computer-assisted proof
([`certificates/`](certificates/README.md)).

The paper studies corotational wave maps from `R^(1+3)` into `S³`, with polar angle `u(s, r)` solving
`u_ss = u_rr + (2/r) u_r − sin(2u)/r²`. Theorem 1.1: near the data of the first excited self-similar solution `f₁`, in `H⁴ × H³` on
a ball slightly larger than the unit ball, a `C¹` hypersurface `{a = 0}` of corotational data separates two open sets.

- On it: blow-up at `(T(v), 0)` with profile `f₁`.
- `a(v) > 0`: earlier blow-up with the stable profile `f₀ = 2 arctan y`, at a unique central time `T̂(v)`, with
  `T − T̂ = c(v) a(v)^(1/λ*) T`, `0.63895162 < c(v) < 0.63895323` and `6.33362532 < λ* < 6.33362533`.
- `a(v) < 0`: regular in a neighbourhood of `(T(v), 0)`.

Not claimed: a global threshold, dispersion or scattering, the size of the neighbourhood, uniqueness of `f₁`, anything outside the corotational class,
anything about gravitational collapse, priority.

Assurance: AI-assisted; computer-assisted proof; AI-assisted adversarial review. Not peer reviewed; not formally verified. Details:
[ASSURANCE.md](ASSURANCE.md).

Version 0.1.1-candidate (corrects the search record of 0.1.0-candidate; theorems, proofs and programs unchanged), doi:[10.5281/zenodo.25756595](https://doi.org/10.5281/zenodo.25756595) (all versions:
doi:[10.5281/zenodo.25704853](https://doi.org/10.5281/zenodo.25704853)); repository
https://github.com/ipitchford/wave-map-blow-up-threshold; author: Anonymous (Evidence Press).

Start with [README.md](README.md), then [ASSURANCE.md](ASSURANCE.md) and [CLAIMS.json](CLAIMS.json).

## Where each step is checked

| Paper | Content | Programs and notes |
|---|---|---|
| Computations 3.1, 3.3; Lemma 3.4 | profile, mode count, growth rate | [`certificates/spectrum/`](certificates/spectrum/README.md) |
| Computations 5.2, 6.5; Appendices A, B | series; negative branch past the vertex | [`certificates/minus/`](certificates/minus/README.md), notes [`MINUS.md`](certificates/minus/MINUS.md) |
| Computation 7.5 | region of capture around `f₀` | [`certificates/f0/`](certificates/f0/README.md), notes [`F0.md`](certificates/f0/F0.md) |
| Computations 5.2, 8.3; (1.6) | series; positive branch into that region; lifetime coefficient | [`certificates/plus/`](certificates/plus/README.md), notes [`PLUS.md`](certificates/plus/PLUS.md) |
| Sections 2, 4, 9 | evolution, hypersurface, exit, proof of the theorem | written proofs only |

## Files

| File | Role |
|---|---|
| [`certificates/replay.sh`](certificates/replay.sh), [`certificates/replay.py`](certificates/replay.py) | driver: `./replay.sh quick\|full [-O]` |
| [`certificates/full.log`](certificates/full.log), [`certificates/quick.log`](certificates/quick.log), [`certificates/controls.log`](certificates/controls.log) | reference transcripts and controls |
| [`refs.bib`](refs.bib), [`wavemap.bbl`](wavemap.bbl) | bibliography |
| [`PROVENANCE.md`](PROVENANCE.md), [`RESEARCH_GATES.json`](RESEARCH_GATES.json) | provenance; comparison with earlier work |
| [`ENVIRONMENT.md`](ENVIRONMENT.md), [`REPLAY_RECEIPT.md`](REPLAY_RECEIPT.md) | environment and replays |
| [`LICENSE`](LICENSE), [`certificates/LICENSE-MIT`](certificates/LICENSE-MIT), [`licences/FONTS.txt`](licences/FONTS.txt) | CC0-1.0 for text and data; MIT for the programs; font licences |
| [`CITATION.cff`](CITATION.cff), [`.zenodo.json`](.zenodo.json) | citation and archive metadata |
| [`.github/workflows/verify.yml`](.github/workflows/verify.yml) | research CI on Linux |
| [`SHA256SUMS`](SHA256SUMS) | checksums |

## Replay

```
cd certificates && ./replay.sh full
```

Expected: exit status 0 and the final line `PASS full | spectrum, f0, plus, minus` (about nine minutes, one thread, no network).
