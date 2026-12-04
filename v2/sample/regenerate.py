"""Regenerate and check the sixteen native streams for the C15-55 closure."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile


JOB = Path("work/golomb14-followup-20261201/native-127-top-band126-C15-55-signed-window-first-20261203")
IDENTITY = ("n", "target", "bits", "prefix", "seed_floor", "seed_row_count", "required_sub_bounds")


def read(path):
    data = path.read_bytes()
    return json.loads(data), sha256(data).hexdigest()


def replay(generator, checker, receipt):
    label = receipt["bits"]
    path = " ".join(str(item) for comparison in receipt["prefix"] for item in comparison)
    with subprocess.Popen(
        [generator, "14", "-", "127", label, path], stdout=subprocess.PIPE,
    ) as search:
        accepted = subprocess.run(
            [checker, "14", "127", label], stdin=search.stdout, stdout=subprocess.PIPE, check=True,
        )
        search.stdout.close()
        if search.wait():
            raise ValueError(f"the generator failed for {label}")
    fresh = json.loads(accepted.stdout)
    if any(fresh[key] != receipt[key] for key in IDENTITY):
        raise ValueError(f"the regenerated subtree uses different premises for {label}")
    print(f"{label} verified with {fresh['nodes']:,} proof nodes", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="directory containing the extracted work folder")
    parser.add_argument("--compiler", default="g++")
    parser.add_argument("--smallest", action="store_true", help="check the smallest subtree only")
    args = parser.parse_args()
    folder = args.archive.resolve() / JOB
    archive, _ = read(folder / "scaled-audit-final.json")
    if archive["pending"] or len(archive["verified"]) != 16:
        raise ValueError("the archived C15-55 cover is incomplete")
    manifest, seed_sha = read(folder / "seed.json")
    if seed_sha != archive["seed_sha256"]:
        raise ValueError("the archived C15-55 seed changed")

    receipts = []
    for label, digest in archive["verified"].items():
        blob, actual = read(folder / "checkpoint-127-20261203" / f"{label}.json")
        if actual != digest or blob["checker"]["bits"] != label:
            raise ValueError(f"the archived receipt changed for {label}")
        receipts.append(blob["checker"])
    receipts.sort(key=lambda proof: (proof["nodes"], proof["bits"]))
    if args.smallest:
        receipts = receipts[:1]

    with tempfile.TemporaryDirectory() as work:
        generator, checker = (Path(work) / name for name in ("search-seeded", "check-seeded"))
        for binary in (generator, checker):
            source = folder / (binary.name + ".cpp")
            if sha256(source.read_bytes()).hexdigest() != manifest["programs"][binary.name]["source"]:
                raise ValueError(f"the archived source changed for {binary.name}")
            subprocess.run(
                [args.compiler, "-O3", "-std=c++20", "-o", binary, source], check=True,
            )
        for receipt in receipts:
            replay(generator, checker, receipt)


if __name__ == "__main__":
    main()