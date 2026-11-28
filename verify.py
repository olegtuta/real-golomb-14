#!/usr/bin/env python3
"""Check the outer cover, then verify stored or regenerated exact certificates."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryFile


ROOT = Path(__file__).resolve().parent
TARGET = 122
MARKS = (0, 4, 6, 20, 35, 52, 59, 77, 78, 86, 89, 99, 122, 127)
SMALLER = (1, 3, 6, 11, 17, 25, 34, 44, 55, 72, 85, 106)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_plan():
    raw = (ROOT / "partition.json").read_bytes()
    plan = json.loads(raw)
    require(plan["schema"] == "real-golomb-14-proof-v1" and plan["target"] == TARGET,
            "wrong proof statement")
    rows = plan["receipts"]
    leaves = set()
    splits = {}
    for row in rows:
        prefix, path = row["prefix"], row["path"]
        require(prefix not in leaves and len(prefix) == len(path) and set(prefix) <= {"0", "1"},
                f"invalid prefix {prefix!r}")
        require(row["variant"] in {f"variant-{n}" for n in range(1, 9)}, "unknown source variant")
        require(row["target"] in (122, 127) and type(row["strict"]) is bool, "insufficient leaf threshold")
        require(row["leaves"] > 0 and row["nodes"] == 2 * row["leaves"] - 1, "invalid tree counts")
        bounds = row["required_sub_bounds"]
        require(set(bounds) == {str(m) for m in range(2, 14)}, "incomplete subruler table")
        for m, value in enumerate(SMALLER, 2):
            require(type(bounds[str(m)]) is int and 1 <= bounds[str(m)] <= value,
                    "unsupported subruler bound")
        leaves.add(prefix)
        for i, (u, v, sign) in enumerate(path):
            require(0 <= u < 91 and 0 <= v < 91 and u != v and sign == (1 if prefix[i] == "0" else -1),
                    f"invalid comparison at {prefix!r}")
            parent = prefix[:i]
            require(splits.setdefault(parent, (u, v)) == (u, v), f"inconsistent split at {parent!r}")
    require(leaves and not leaves.intersection(splits) and "" in (leaves | splits.keys()),
            "missing root or internal node listed as leaf")
    for stem in splits:
        require(all(stem + bit in splits or stem + bit in leaves for bit in "01"),
                f"missing child at {stem!r}")
    require(len(rows) == plan["streams"] and len(splits) == len(rows) - 1, "incorrect cover size")
    require(sum(row["stream_bytes"] for row in rows) == plan["bytes"], "incorrect stream total")
    differences = sorted(b - a for a, b in combinations(MARKS, 2))
    require(MARKS[-1] == 127 and differences[0] >= 1 and len(set(differences)) == 91,
            "invalid upper witness")
    return rows


def build(rows, destination, compiler, *, generators):
    binaries = {}
    for variant in sorted({row["variant"] for row in rows}):
        sources = ROOT / "src" / variant
        output = destination / variant
        output.mkdir()
        for stem in ("checker", "generator") if generators else ("checker",):
            subprocess.run([compiler, "-std=c++20", "-O3", str(sources / f"{stem}.cpp"),
                            "-o", str(output / stem)], check=True)
        binaries[variant] = output
    return binaries


def generator_args(row, variant):
    path = " ".join(str(value) for triple in row["path"] for value in triple)
    return [str(variant / "generator"), "14", "-", str(row["target"]), row["prefix"], path]


def relay(source, destination, archive=None):
    digest = sha256()
    count = 0
    for block in iter(lambda: source.read(256 * 1024), b""):
        digest.update(block)
        count += len(block)
        destination.write(block)
        if archive is not None:
            archive.write(block)
    return count, digest.hexdigest()


def confirm_report(row, result):
    expected = {"n": 14, "target": row["target"], "bits": row["prefix"], "prefix": row["path"],
                "required_sub_bounds": row["required_sub_bounds"], "witness": list(MARKS)}
    for key, value in expected.items():
        require(result[key] == value, f"checker reported a different {key}")
    require(result.get("strict_lower", False) is row["strict"], "checker used a different strictness")
    require(result["leaves"] > 0 and result["nodes"] == 2 * result["leaves"] - 1, "incomplete subtree")


def verify_stream(row, stream, variant, *, archive=None):
    command = [str(variant / "checker"), "14", str(row["target"]), row["prefix"]]
    with TemporaryFile() as output, TemporaryFile() as errors:
        with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=output, stderr=errors) as check:
            try:
                with check.stdin:
                    count, digest = relay(stream, check.stdin, archive)
            except BrokenPipeError:
                check.wait()
                errors.seek(0)
                raise ValueError(errors.read().decode(errors="replace")) from None
            if check.wait():
                errors.seek(0)
                raise ValueError(errors.read().decode(errors="replace"))
            output.seek(0)
            result = json.load(output)
    confirm_report(row, result)
    same = (count == row["stream_bytes"] and digest == row["stream_sha256"]
            and result["nodes"] == row["nodes"] and result["leaves"] == row["leaves"])
    return {"prefix": row["prefix"], "target": row["target"], "stream_bytes": count,
            "stream_sha256": digest, "matches_archived_digest": same}


def verify_generated(row, variant, *, archive=None):
    with TemporaryFile() as errors:
        with subprocess.Popen(generator_args(row, variant), stdout=subprocess.PIPE, stderr=errors) as search:
            try:
                with search.stdout:
                    result = verify_stream(row, search.stdout, variant, archive=archive)
            except BaseException:
                search.terminate()
                raise
            if search.wait():
                errors.seek(0)
                raise ValueError(errors.read().decode(errors="replace"))
    return result


def verify_sample(row, variant):
    path = ROOT / "certificates" / f"{row['prefix']}.rgc"
    with path.open("rb") as stream:
        result = verify_stream(row, stream, variant)
    require(result["matches_archived_digest"], f"sample checksum mismatch: {path.name}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("audit", "samples", "replay"))
    parser.add_argument("--prefix", action="append", help="restrict regeneration to specified regions")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--compiler", default="g++")
    parser.add_argument("--require-original-digest", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1 or (args.mode != "replay" and args.prefix):
        parser.error("use positive --jobs and use --prefix only with replay")
    rows = check_plan()
    if args.mode == "audit":
        print(f"Checked the outer cover of {len(rows)} regions and the length-127 ruler.")
        return
    if args.mode == "samples":
        stored = {path.stem for path in (ROOT / "certificates").glob("*.rgc")}
        require(stored and stored <= {row["prefix"] for row in rows}, "unexpected sample collection")
        rows = [row for row in rows if row["prefix"] in stored]
    elif args.prefix:
        requested = set(args.prefix)
        rows = [row for row in rows if row["prefix"] in requested]
        require({row["prefix"] for row in rows} == requested, "unknown prefix")

    from tempfile import TemporaryDirectory

    with TemporaryDirectory(prefix="golomb14-") as build_dir:
        binaries = build(rows, Path(build_dir), args.compiler, generators=args.mode == "replay")
        check = verify_sample if args.mode == "samples" else verify_generated
        with ThreadPoolExecutor(max_workers=args.jobs) as workers:
            futures = [workers.submit(check, row, binaries[row["variant"]]) for row in rows]
            for index, future in enumerate(as_completed(futures), 1):
                result = future.result()
                if args.require_original_digest:
                    require(result["matches_archived_digest"], f"changed stream: {result['prefix']}")
                print(json.dumps({"completed": index, **result}), flush=True)
    if args.mode == "replay" and not args.prefix:
        print("Verified the lower bound 122, conditional on the cited subruler bounds.")
    else:
        print(f"Verified {len(rows)} selected regions.")


if __name__ == "__main__":
    main()
