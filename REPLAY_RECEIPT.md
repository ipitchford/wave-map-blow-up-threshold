# Replay receipt

Environment: CPython 3.14.7, python-flint 0.9.0, FLINT 3.6.0; Apple M2, macOS (arm64).

## Before the package was assembled (28 December 2026)

From a fresh extraction of the certificate archive, whose files are shipped unchanged in `certificates/`:

| Command | Result |
|---|---|
| `./replay.sh quick` | exit 0, `PASS quick \| partial checks only \| spectrum, f0, plus, minus` |
| `./replay.sh quick -O` | exit 0, same final line |
| `./replay.sh full` | exit 0, `PASS full \| spectrum, f0, plus, minus` |

The reference transcripts are `certificates/quick.log` and `certificates/full.log`.

## Before publication

The frozen release archive is replayed once more from a fresh extraction with `./replay.sh full -O`. The result is given in the release
notes on GitHub. The research CI runs the quick replay on Linux for the tagged commit.

## Version 0.1.1-candidate (29 December 2026)

The programs, the data and the logs in `certificates/` are identical, file by file, to those of version 0.1.0-candidate; the SHA-256 digests were compared. The replays described above were made on the files of version 0.1.0-candidate and were not repeated. The research CI runs the quick replay on this version.
