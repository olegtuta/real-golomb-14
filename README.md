# A lower bound for real Golomb rulers with fourteen marks

[Version 2](v2/README.md) proves the exact minimum is **127** and provides the new preprint and verification files.

This repository accompanies the preprint by Oleg Kyzlasov. It establishes
`122 <= G_R(14) <= 127`, where each positive indexed distance is at least
one and any two indexed distances differ by at least one.

## Contents

- `partition.json` gives the 1,062 regions of the proof, their comparison paths,
  and the recorded SHA-256 digests and counts of their exact certificate streams.
- `certificates/` contains 57 original streams for small regions. Every other stream
  can be regenerated from its partition entry and the sources in `src/`.
- `verify.py` checks the partition and the upper-bound ruler, then builds and
  runs the separate C++ checkers on stored or regenerated streams.
- `check_samples.py` checks all supplied streams in pure Python with arbitrary
  precision integers.
- `prior-work/` identifies the published certificates for the smaller rulers
  used as premises. The Zenodo verification archive includes the original
  thirteen-mark kit and its dependencies for offline use.

## Check the files

Run from this directory with Python 3.10 or later.

```sh
python3 -I verify.py audit
python3 -I check_samples.py
```

The first command checks the outer tree and the upper-bound ruler. The second
also checks the archived regions in exact arithmetic. Use the full replay below
to check the remaining inner trees.

### Replay the full proof

Use Linux or WSL with a C++20 compiler supporting `__int128` and the POSIX
`getline` function. GCC 13.3 was used for the source builds on Ubuntu 24.04.
The order-fourteen verifier needs no external solver or Python packages.

```sh
python3 -I verify.py samples
python3 -I verify.py replay --prefix 110111100010 --require-original-digest
python3 -I verify.py replay --jobs 4 | tee replay.log
```

The last command regenerates and verifies each of the 1,062 streams. Generation
and checking run in separate processes. A single stream can be selected with
`--prefix`, which may be repeated. Use Bash with `set -o pipefail` if piping
through `tee` and relying on the shell's exit code.

The reported streams produced about 683 GB of uncompressed data in total.
The verifier reads them through pipes without saving them to disk. Full replay
is substantially longer than the sample checks. The `--require-original-digest` switch additionally requires
byte-for-byte reproduction of the archived digests and counts. On another
toolchain an exact checker can accept a different stream for the same region.
In that case `matches_archived_digest` is false. The checker still validates the
entire regenerated tree against the intended comparison path and bound.

The proof uses known certified subruler bounds through thirteen marks.
For a replay of those premises, see [prior-work/README.md](prior-work/README.md).

### Stream records

All gap and interval indices are zero-based. Intervals are ordered
lexicographically by their left and right marks. A stream begins with
`RGC1 14 T` or `RGCX 14 T` for a strict certificate, followed by a `W`
record giving the upper witness and an `H` record with the region's prefix
length and comparison triples. A triple `u v s` means
`s * (d[u] - d[v]) >= 1`.

- `P mask` sums the indexed distances selected by the mask.
- `C mask` sums their complements in the total length.
- `N anchor sign mask` sums signed differences to a common anchor, with the
  sign selecting the proper containment direction. The checker verifies it.
- `B u v` begins two subtrees in preorder, with comparison signs +1 and -1.
- `L q ref weight ...` lists the integer identity at a leaf. Nonnegative row
  references index the initial distance rows, the reflection row and then the
  appended packing rows. Negative references `-k-1` index the active path
  at position `k`. Both signs of each branch must be present.

The checker reconstructs every inequality from these records and verifies
the complete tree. An `L` record proves a lower bound when `q > 0`, and
certifies infeasibility when `q = 0` and the summed right-hand side is positive.

## Attribution

The native generators extend the MIT-licensed
[golomb-r11](https://github.com/Sisyphus-usiy/golomb-r11/tree/db1368fabd005c24ef92cfa630a2bb7933b68584)
implementation. Its license is included as `LICENSE-upstream`. The third-party
prior-work archive retains its original notices and is credited separately.
