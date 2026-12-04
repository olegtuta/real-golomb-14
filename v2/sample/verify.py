"""Check the supplied target-127 stream with a freshly compiled verifier."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", default="g++")
    args = parser.parse_args()
    base = Path(__file__).resolve().parent
    receipt = json.loads((base / "c15-55-sample.json").read_bytes())
    proof = receipt["checker"]
    digest, size = sha256(), 0
    with tempfile.TemporaryDirectory() as work:
        checker = Path(work) / "check"
        subprocess.run(
            [args.compiler, "-O2", "-std=c++20", "-o", checker, base / "check-seeded.cpp"],
            check=True,
        )
        with gzip.open(base / "c15-55-sample.rgcu.gz", "rb") as stream, subprocess.Popen(
            [checker, str(proof["n"]), str(proof["target"]), proof["bits"]],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE,
        ) as process:
            while chunk := stream.read(1024 * 1024):
                digest.update(chunk)
                size += len(chunk)
                process.stdin.write(chunk)
            process.stdin.close()
            checked = json.load(process.stdout)
            if process.wait() or checked != proof:
                raise ValueError("the checker rejected the proof or reported a different scope")
    if size != receipt["stream_bytes"] or digest.hexdigest() != receipt["stream_sha256"]:
        raise ValueError("the uncompressed certificate differs from its manifest")
    print(f"Verified the target-{proof['target']} subtree ({proof['nodes']:,} proof nodes).")


if __name__ == "__main__":
    main()