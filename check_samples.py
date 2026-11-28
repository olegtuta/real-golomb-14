#!/usr/bin/env python3
"""Verify the included proof streams with Python integers and no compiled code."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify import MARKS, ROOT, check_plan, require


INTERVALS = [(i, j) for i, j in combinations(range(14), 2)]
ROWS = [tuple(int(i <= k < j) for k in range(13)) for i, j in INTERVALS]


def comparison(u, v, sign):
    require(u in range(91) and v in range(91) and u != v and sign in (-1, 1), "invalid split")
    return tuple(sign * (a - b) for a, b in zip(ROWS[u], ROWS[v], strict=True)) + (1,)


def selected(mask):
    require(0 < mask < (1 << 91), "invalid packing mask")
    return [index for index in range(91) if (mask >> index) & 1]


def packing(record, fields):
    if record in ("P", "C"):
        (mask,) = fields
        indices = selected(mask)
        if record == "C":
            require(INTERVALS.index((0, 13)) not in indices, "zero complement")
        terms = [ROWS[i] if record == "P" else tuple(1 - a for a in ROWS[i]) for i in indices]
    else:
        anchor, sign, mask = fields
        require(anchor in range(91) and sign in (-1, 1), "invalid translated packing")
        terms = [tuple(sign * (a - b) for a, b in zip(ROWS[i], ROWS[anchor], strict=True))
                 for i in selected(mask)]
        require(all(min(term) == 0 and max(term) == 1 for term in terms), "non-nested interval")
    size = len(terms)
    return tuple(map(sum, zip(*terms, strict=True))) + (size * (size + 1) // 2,)


def verify(row, data):
    require(len(data) == row["stream_bytes"] and sha256(data).hexdigest() == row["stream_sha256"],
            "stream differs from its receipt")
    records = iter(line.split() for line in data.decode("ascii").splitlines())
    header = "RGCX" if row["strict"] else "RGC1"
    target = row["target"]
    require(next(records) == [header, "14", str(target)], "certificate header")
    require(next(records) == ["W", *map(str, MARKS)], "upper witness differs")
    prefix = row["path"]
    require(next(records) == ["H", str(len(prefix)), *(str(v) for step in prefix for v in step)],
            "certificate prefix differs")
    bounds = row["required_sub_bounds"]
    available = [v + (bounds[str(j - i + 1)] if (i, j) != (0, 13) else 91,)
                 for (i, j), v in zip(INTERVALS, ROWS, strict=True)]
    available.append((-1,) + (0,) * 11 + (1, 1))
    path = [comparison(*step) for step in prefix]

    def tree():
        record, *tokens = next(records)
        fields = tuple(map(int, tokens))
        while record in ("P", "C", "N"):
            available.append(packing(record, fields))
            record, *tokens = next(records)
            fields = tuple(map(int, tokens))
        if record == "B":
            u, v = fields
            path.append(comparison(u, v, 1))
            first = tree()
            path[-1] = comparison(u, v, -1)
            second = tree()
            path.pop()
            return first + second
        require(record == "L" and len(fields) >= 3 and len(fields) % 2 == 1, "invalid leaf")
        q, *terms = fields
        require(q >= 0, "negative length multiplier")
        total = [0] * 14
        for ref, weight in zip(terms[::2], terms[1::2], strict=True):
            require(weight > 0 and -len(path) <= ref < len(available), "invalid weighted row")
            inequality = available[ref] if ref >= 0 else path[-ref - 1]
            for index, value in enumerate(inequality):
                total[index] += weight * value
        require(total[:13] == [q] * 13, "wrong length coefficients")
        require(total[13] > q * target if q == 0 or row["strict"] else total[13] >= q * target,
                "insufficient bound")
        return 1

    require(tree() == row["leaves"] and next(records, None) is None, "incomplete or surplus records")


def main():
    rows = {row["prefix"]: row for row in check_plan()}
    paths = sorted((ROOT / "certificates").glob("*.rgc"))
    require(paths, "no example streams")
    for path in paths:
        verify(rows[path.stem], path.read_bytes())
    print(f"Verified {len(paths)} stored subtree certificates with Python integers.")


if __name__ == "__main__":
    main()
