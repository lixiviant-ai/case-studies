"""Control for whether the tutorial's three-type feasibility calculation is informative in model.
Replace each test profile with the training mean. This is a model-consistency check, never a validation cohort.
"""
import argparse
from collections import Counter
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from study import D, T, TARGET, changed, interval, need, panel, read, sources, table


def test(folder, out):
    with TemporaryDirectory() as temp:
        ids, data = read(sources(folder, False), Path(temp))
    data = np.stack([np.column_stack([data[d + "_" + j] for j in T]) for d in D])
    t = list(ids).index(TARGET)
    results = []
    for i, d in enumerate(D):
        train = np.delete(data, i, axis=0)
        ix = panel(train, ids)
        j = np.r_[ix, t]
        m = train.mean(0)
        for mode, pad in [("known_mean", 0), ("training_range", 0), ("training_range", 0.10), ("training_range", 0.25)]:
            ref = m[None, j, :] if mode == "known_mean" else train[:, j, :]
            start = interval(ref, m[j] @ np.array([0.10, 0.90, 0]), pad)
            for w, n, factor in product((0.1, 0.2, 0.3), (0, 0.1), (0.75, 1.0, 1.25)):
                end = m.copy()
                end[:, 0] = changed(m[:, 0], t, ix, factor)
                finish = interval(ref, end[j] @ np.array([w, 1 - w - n, n]), pad)
                flags = [start[0], finish[0]]
                need(not any("incompatible" in f for f in flags), "Training mean must fit")
                delta = (factor - 1) * m[t, 0]
                lo = hi = ""
                if "zero_possible" in flags:
                    res = "possible_absence"
                else:
                    lo = finish[1] - start[2]
                    hi = finish[2] - start[1]
                    need(lo - 1e-5 <= delta <= hi + 1e-5, "Truth outside bounds")
                    res = "up" if lo > 1e-5 else "down" if hi < -1e-5 else "equality" if max(abs(lo), abs(hi)) < 1e-5 else "unresolved"
                if mode == "known_mean":
                    need(res == {0.75: "down", 1.0: "equality", 1.25: "up"}[factor], "Known mean recovery")
                results.append(
                    dict(
                        excluded_donor=d,
                        reference=mode,
                        pad=pad,
                        w8=w,
                        nk=n,
                        multiplier=factor,
                        delta=delta,
                        lower=lo,
                        upper=hi,
                        result=res,
                    )
                )
    table(out / "compatible_control.csv", results)
    for mode in sorted({(r["reference"], r["pad"]) for r in results}):
        print(mode, Counter(r["result"] for r in results if (r["reference"], r["pad"]) == mode))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--raw", type=Path, required=True)
    p.add_argument("--out", type=Path, default=Path("new_checks"))
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    test(args.raw, args.out)
