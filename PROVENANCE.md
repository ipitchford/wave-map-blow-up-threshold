# Provenance

- Author of record: Anonymous. Published by Evidence Press (https://evidencepress.org). The work is AI-assisted: the proof, the paper
  and the programs were developed with AI systems and checked by AI-assisted adversarial review (see `ASSURANCE.md`). Not peer reviewed.
- Version 0.1.1-candidate, released 29 December 2026; doi:10.5281/zenodo.25756595 (all versions: doi:10.5281/zenodo.25704853). It follows version 0.1.0-candidate, released 28 December 2026; doi:10.5281/zenodo.25704856.

## Change since version 0.1.0-candidate

Version 0.1.0-candidate (doi:[10.5281/zenodo.25704856](https://doi.org/10.5281/zenodo.25704856)) contains an incorrect search record. Its file `RESEARCH_GATES.json` listed four strings as search queries that were descriptions of topics, written when the file was compiled. They were not strings sent to a search service, and the file named the same set of services against each of them. The file also said that abstracts were searched up to 28 December; the newest arXiv listing was that of 25 December.

In this version the file lists the strings as they were sent, each with its service and time. It also says that the sources in its reading list were read in part. `ASSURANCE.md` now reports the advice of the last reviewer, and says that the credits to earlier literature added after that review were checked by the producer only.

The theorems, the proofs and the programs are unchanged. Every file in `certificates/` is identical to version 0.1.0-candidate, and the text of the paper differs only in the date, the version and the DOI.

## Source files and their digests

The paper, its bibliography and the certificate archive were frozen on 28 December 2026. One change was made at publication: the `\date`
line of `wavemap.tex` now also prints the version, the word "unrefereed" and the DOI on the first page, and the PDF was rebuilt. Nothing else in the
text changed; the numbering and the 29 pages are the same.

| File in this package | Frozen SHA-256 | Shipped |
|---|---|---|
| `wavemap.tex` | `98fd7e2e380ff28144078b09f2709f29f5e1b07131c1d08a6c085e923a3cb12c` | `8af23d5a010a7c3d16cabfd4c9849f45ac9b58f6f9c365c92c373067dcdb4858` (date line only) |
| `wavemap.pdf` | `518282e984e6e41fe82938213dd1fbbb1d83e054a218191330b815dc95fc5333` | rebuilt (see `SHA256SUMS`) |
| `refs.bib` | `748c69c48ffc9a132c05cbda06b3cb2f5faa7945c6c7cef4780f091db8f63242` | identical |
| `wavemap.bbl` | `c324eb0a2beeb25006924921b5d9ce6579f817a326be0b229024952d286a7ef3` | regenerated; differs only in line breaks |
| `certificates/` | `f46c22932875b424a087bbebffff0202359d8d5e08bbc849310bcd823a0e1aa5` (the ZIP `wave-map-certificates.zip`) | all 41 files identical; the top folder `release-certs/` was renamed |

`certificates/SHA256SUMS` lists the digests of the certificate files, and `certificates/INPUTS.sha256` binds the programs and data that the driver runs.

The PDF was built with pdfTeX 1.40.29 and `amsart` by `latexmk -norc -pdf -interaction=nonstopmode -halt-on-error wavemap.tex` with `SOURCE_DATE_EPOCH`
set to 29 December 2026: 29 pages, no warnings and no overfull boxes. Its extracted text equals that of the frozen PDF apart from the date line.
A rebuild need not be byte-identical.

## Files written for publication

`README.md`, `ASSURANCE.md`, `CLAIMS.json`, `RESEARCH_GATES.json`, `AI_INDEX.md`, `ENVIRONMENT.md`, `REPLAY_RECEIPT.md`, this file, `LICENSE`,
`licences/FONTS.txt`, `CITATION.cff`, `.zenodo.json`, `.github/workflows/verify.yml` and `SHA256SUMS`.
