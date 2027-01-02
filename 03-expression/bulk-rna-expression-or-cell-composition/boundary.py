"""Exact decimal inputs, two-component conditional sensitivity. No files or network."""
from fractions import Fraction as Q
from itertools import product
import argparse
import json


def box(y0, y1, w0, w1, b):
    """Endpoints on closed, independent boxes. The same background b applies twice."""
    if any(lo > hi for lo, hi in (y0, y1, w0, w1, b)):
        raise ValueError("Lower bounds must come first")
    if b[0] < 0 or min(y0[0], y1[0]) <= b[1]:
        raise ValueError("This calculator requires both bulk signals strictly above a nonnegative background")
    if not all(0 < lo <= hi <= 1 for lo, hi in (w0, w1)):
        raise ValueError("Use positive RNA shares no greater than 1. Zero permits absence")

    def component(y, w, bg):
        return bg + (y - bg) / w

    records = []
    for x, y, p, q, bg in product(y0, y1, w0, w1, b):
        m = component(y, q, bg) / component(x, p, bg)
        records.append((m, (x, y, p, q, bg)))
    lo, hi = min(records), max(records)
    state = (
        "increase"
        if lo[0] > 1
        else "decrease"
        if hi[0] < 1
        else "equality_forced"
        if lo[0] == hi[0] == 1
        else "unresolved"
    )
    return dict(state=state, lo=lo, hi=hi)


def cd8share(f, r):
    if not (0 < f < 1 and r > 0):
        raise ValueError("Two positive populations and a positive yield ratio are required")
    return f * r / (1 - f + f * r)


def pilot():
    a, b = Q("538.216797539064"), Q("1.99249727130834")
    s = Q(1, 10) * a + Q(9, 10) * b
    y = Q(3, 10) * Q(3, 4) * a + Q(7, 10) * b
    cut = (y - b) / (a - b)
    return a, b, s, y, cut


def interval(text):
    vals = tuple(Q(t) for t in text.split(","))
    if len(vals) == 1:
        return vals * 2
    if len(vals) != 2:
        raise ValueError("Use a scalar or two comma-separated endpoints")
    return vals


def main():
    a, b, s, y, cut = pilot()
    p = argparse.ArgumentParser(
        description="Each option is a decimal or a low,high pair. For the bundled example run without arguments."
    )
    for k in ("y0", "y1", "w0", "w1", "b"):
        p.add_argument("--" + k, help="Comparable linear values for y0, y1 and shared b. RNA shares for w0 and w1.")
    kw = vars(p.parse_args())
    if not any(kw.values()):
        args = [(s, s), (y, y), (Q(".1"),) * 2, (Q(".2"), Q(".3")), (b, b)]
        print("Pilot only. Equal-expression final share =", float(cut))
    elif not all(kw.values()):
        p.error("Supply all five options together to avoid silently borrowing example inputs")
    else:
        try:
            args = [interval(v) for v in kw.values()]
        except (ValueError, ZeroDivisionError) as e:
            p.error(str(e))
    try:
        answer = box(*args)
    except ValueError as e:
        p.error(str(e))
    result = {"decision": answer["state"], "assumption": "common fixed background within each pair of observations"}
    for k in ("lo", "hi"):
        v, w = answer[k]
        result[k] = {"multiplier": float(v), "exact": str(v), "inputs": {n: str(z) for n, z in zip(kw, w)}}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
