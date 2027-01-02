"""Exact sign check when an independent bound on w1 - w0 is available. No external dependencies.
Takes exact Y0, Y1, and B. Supply positive marginal share intervals and a paired-change interval
in fractions, e.g. 0.17,0.23 for a gain between 17 and 23 percentage points. This program requires
all six options when giving custom inputs. Use boundary.py for unlinked intervals.
"""
import argparse
import csv
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from boundary import interval, pilot


def result(y0, y1, w0, w1, b, change):
    if b < 0 or min(y0, y1) <= b:
        raise ValueError("Require both readings above common nonnegative background")
    if not all(0 < a <= z <= 1 for a, z in (w0, w1)):
        raise ValueError("Require 0 < low <= high <= 1")
    if not -1 <= change[0] <= change[1] <= 1:
        raise ValueError("Invalid change interval")
    # All bounds have the form a*w0 + b*w1 <= c. A linear functional reaches its optimum
    # at a vertex of this closed bounded polygon, including segments and singletons.
    H = [
        (1, 0, w0[1]),
        (-1, 0, -w0[0]),
        (0, 1, w1[1]),
        (0, -1, -w1[0]),
        (-1, 1, change[1]),
        (1, -1, -change[0]),
    ]
    R = (y1 - b) / (y0 - b)
    checks = []
    for (a, k, c), (d, e, f) in combinations(H, 2):
        det = a * e - d * k
        if not det:
            continue
        x = (e * c - f * k) / det
        y = (a * f - c * d) / det
        if not all(r * x + s * y <= t for r, s, t in H):
            continue
        m = (b + (y1 - b) / y) / (b + (y0 - b) / x)
        gap = y - R * x
        if ((gap > 0) != (m < 1)) or ((gap < 0) != (m > 1)):
            raise ArithmeticError("Sign identity")
        checks.append((gap, x, y, m))
    if not checks:
        raise ValueError("No admissible share pair. Check the joint constraints")
    lo = min(checks)
    hi = max(checks)
    state = (
        "decrease"
        if lo[0] > 0
        else "increase"
        if hi[0] < 0
        else "equality_forced"
        if lo[0] == hi[0] == 0
        else "unresolved"
    )
    r = {"decision": state, "R": float(R)}
    # The two boundary pairs extremize the linear sign criterion; their ratios need not be ratio extrema.
    for name, row in [("min_gap", lo), ("max_gap", hi)]:
        for k, v in zip(("gap", "w0", "w1", "example_ratio"), row):
            r[name if k == "gap" else name + "_" + k] = float(v)
    return r


def demo(out):
    _, b, y0, y1, _ = pilot()
    critical = F(".13") * ((y1 - b) / (y0 - b) - 1)
    print("Critical lower bound on gain in percentage points", float(critical * 100))
    rows = []
    for lo, hi in [(".14", ".26"), (".16", ".24"), (critical, F(".23")), (".17", ".23"), (".20", ".20")]:
        r = result(y0, y1, interval(".07,.13"), interval(".27,.33"), b, (F(lo), F(hi)))
        rows.append(dict(gain_min_pp=float(F(lo) * 100), gain_max_pp=float(F(hi) * 100), **r))
        print(rows[-1]["gain_min_pp"], r["decision"], r["min_gap_w0"], r["min_gap_w1"], r["min_gap_example_ratio"])
    if [r["decision"] for r in rows] != ["unresolved"] * 3 + ["decrease"] * 2:
        raise ArithmeticError("Pilot failed")
    if out:
        out.mkdir(parents=True, exist_ok=True)
        with (out / "paired_change.csv").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("y0", "y1", "w0", "w1", "b", "change"):
        p.add_argument("--" + k)
    p.add_argument("--out", type=Path, help="Write demo CSV when running without custom inputs")
    args = vars(p.parse_args())
    path = args.pop("out")
    if not any(args.values()):
        demo(path)
    elif not all(args.values()) or path:
        p.error("Supply all six inputs for a custom calculation without --out")
    else:
        try:
            print(
                json.dumps(
                    result(**{k: (interval(v) if k in ("w0", "w1", "change") else F(v)) for k, v in args.items()}),
                    indent=2,
                )
            )
        except (ValueError, ZeroDivisionError) as e:
            p.error(str(e))
