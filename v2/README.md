# The minimum length of a real Golomb ruler with fourteen marks

Oleg Kyzlasov, version 2, 4 December 2026.

The minimum is **127** when the marks are real, each positive distance
is at least one, and distances from different pairs of marks differ by
at least one. The first version established the interval [122, 127].
The certificate for this version excludes the remaining lengths.

- [Preprint (PDF)](golomb14.pdf) and [LaTeX source](golomb14.tex)
- [Final coverage report](coverage-127-global-complete-20261204.json)
- [Coverage replay](replay.py) and [archive](https://github.com/olegtuta/real-golomb-14/releases/download/v2.0/golomb14-v2-audit.zip)
- [Exact subtree example](sample/)

The final report links to the lower bound of 126, the initial
target-127 partition, the refined upper-band cover, and the two final
closures. The archive keeps the original bytes of the review inputs.
Its native receipts record the results and SHA-256 digests of the
proof streams accepted by separate exact checkers when the searches ran.

## Verify the archived coverage

Use Windows with Python 3.12. The replay uses the archived path
spellings when comparing manifests and reads the extracted files.
Download the ZIP to this directory. The [checksums](SHA256SUMS)
identify the release files. Extract the ZIP outside the original
working tree.
The audit takes several minutes and reads large JSON files. Allow
at least 2 GB of free disk space for the extracted archive.

```powershell
py -3.12 -m pip install -r requirements.txt
$audit = Join-Path $env:TEMP 'golomb14-v2-audit'
py -3.12 -m zipfile -e golomb14-v2-audit.zip $audit
py -3.12 -B replay.py $audit
```

The replay checks the reversal prerequisites, the lower bound of 125,
the two independently closed original branches, and the final
composition at 127. Run an individual stage with
`--phase reversals17`, `reversals18`, `floor125`, `a`, `b`, or
`global`. A successful final stage reports `verified exact minimum 127`.
The argument of `replay.py` is the directory containing the extracted
`work` and `noema` folders.

This replay checks coverage, rational witnesses, and the scope and
digests of archived receipts. The large raw native proof streams
were streamed through independent verifiers during the computation.
The ZIP contains their archived checker outputs and sources used by
the coverage audit. It does not contain every raw proof stream or
provide a one-command leaf-by-leaf regeneration of all streams.

## Check a complete native subtree

Under Linux or WSL, from this directory run:

```sh
python3 -B sample/verify.py
```

This command compiles the separate C++20 checker and streams the
supplied gzip certificate through it. The sample is a freshly generated
subtree of C15-55 with 792,025 proof nodes. Its manifest records the
exact comparison path, checker output and uncompressed SHA-256.
The matching C++ generator is included. This example certifies the
stated subtree, under its checked comparison and distance-window
premises. The coverage replay checks the premises for the full
C15-55 closure.

To regenerate and check the sixteen native streams for that closure,
run `python3 -B sample/regenerate.py /path/to/extracted/archive`.
This is a longer computation. Add `--smallest` to check only the
smallest subtree first. Regenerated streams can differ in size from
the recorded streams because they start from the individual subtree
prefixes. The exact checker verifies the scope and bound in either case.

The first version and its independent verification instructions are
preserved in the [repository root](../README.md). The native generator
extends the MIT-licensed implementation cited there. Its notice is
included as [LICENSE-upstream](../LICENSE-upstream). The subruler
premises and their published sources are listed in the preprint and in
[prior-work](../prior-work/README.md).
