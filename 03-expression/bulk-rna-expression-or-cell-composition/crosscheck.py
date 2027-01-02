"""Independent recalculation straight from GEO using fraction-arithmetic polygon clipping for panel refusals."""
import argparse
import csv
import gzip
import hashlib
import itertools
import math
from decimal import Decimal as Dec
from fractions import Fraction as F
from pathlib import Path


def demand(cond, note):
    if not cond:
        raise RuntimeError(note)


def read(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def save(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def near(x, y):
    demand(math.isclose(float(x), float(y), abs_tol=2e-7, rel_tol=1e-9), f"{x} vs {y}")


def feasible(constraints):
    # Clip the simplex in coordinates (CD8, NK) with exact fraction inequalities a*p + b*q <= c.
    poly = [(F(0), F(0)), (F(1), F(0)), (F(0), F(1))]
    for _, _, a, b, c in constraints:
        new = []
        for h, i in zip(poly, poly[1:] + poly[:1]):
            u = a * h[0] + b * h[1] - c
            v = a * i[0] + b * i[1] - c
            if u <= 0:
                new.append(h)
            if u * v < 0:
                t = u / (u - v)
                new.append((h[0] + t * (i[0] - h[0]), h[1] + t * (i[1] - h[1])))
        poly = new
        if not poly:
            return False
    return bool(poly)


def core(constraints):
    cur = constraints.copy()
    for row in constraints:
        without = [r for r in cur if r != row]
        if not feasible(without):
            cur = without
    demand(
        len(cur) <= 3 and not feasible(cur) and all(feasible(cur[:i] + cur[i + 1 :]) for i in range(len(cur))),
        "Infeasible core failed",
    )
    return cur


def run(raw, out):
    path = raw / "GSE107011_Processed_data_TPM.txt.gz"
    demand(
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "8c4abbdd4a118a051e7ef8ef4858568a3e67e60135733b06dab80b430efc1eb9",
        "Unexpected GEO source",
    )
    panels = read(out / "panel.csv")
    genes = {e["gene"] for e in panels}
    target = "ENSG00000153563.15"
    genes.add(target)
    totals = {}
    samples = {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        rows = csv.reader(f, delimiter="\t")
        names = next(rows)
        js = [j for j, n in enumerate(names) if n.endswith(("_CD8_naive", "_CD4_naive", "_NK"))]
        demand(len(js) == 12, "Sample labels")
        for j in js:
            totals[j] = Dec(0)
        for row in rows:
            if row[0].startswith("ERCC-"):
                continue
            for j in js:
                totals[j] += Dec(row[j])
            if row[0] in genes:
                samples[row[0]] = {j: F(row[j]) for j in js}
    vals = {g: {names[j]: v * 1000000 / F(totals[j]) for j, v in r.items()} for g, r in samples.items()}

    def get(g, d):
        return tuple(vals[g][d + "_" + k] for k in ("CD8_naive", "CD4_naive", "NK"))

    profile = read(out / "profiles.csv")
    donors = [e["donor"] for e in profile]
    demand(set(donors) == {"925L", "9JD4", "DZQV", "G4YW"} and len(donors) == 4, "Donors")
    truth = {r["case"]: r for r in read(out / "truth.csv")}
    demand(len(truth) == 72, "Grid")
    conflict_rows = []
    bounds = []
    for row in profile:
        d = row["donor"]
        a, b, n = get(target, d)
        for col, v in zip(("cd8", "cd4", "nk"), (a, b, n)):
            near(v, row[col])
        y0 = (a + 9 * b) / 10
        y1 = (9 * a + 28 * b) / 40
        y2 = (3 * a + 32 * b + 4 * n) / 40
        for key, v in dict(
            start=y0,
            end=y1,
            ratio=y1 / y0,
            break_even=(y1 - b) / (a - b),
            nk_end=y2,
            nk_ratio=y2 / y0,
            assuming_no_nk=(10 * y2 - 9 * b) / a,
            nk_break=(y2 - y0) / (n - b),
        ).items():
            near(row[key], v)
        markers = [q["gene"] for q in panels if q["donor"] == d]
        demand(
            len(set(markers)) == 24 and all(g.split(".")[0] not in ["ENSG00000153563", "ENSG00000172116"] for g in markers),
            "Marker exclusion",
        )
        for pct, nkp in itertools.product((10, 20, 30), (0, 10)):
            p, q = F(pct, 100), F(nkp, 100)
            cons = []
            for g in markers:
                x, y, z = get(g, d)
                obs = p * x + q * z + (1 - p - q) * y
                columns = list(zip(*(get(g, u) for u in donors if u != d)))
                for label, coef in [("lower", 1), ("upper", -1)]:
                    vec = [max(0, min(c) - max(c) / 4) if coef == 1 else F(5, 4) * max(c) for c in columns]
                    s, t, u = vec
                    cons.append((g, label, coef * (s - t), coef * (u - t), coef * (obs - t)))
            demand(not feasible(cons), "Unexpected compatible 25 percent reference")
            subset = core(cons)
            for g, label, aa, bb, cc in subset:
                conflict_rows.append(
                    dict(donor=d, w8_pct=pct, nk_pct=nkp, gene=g, edge=label, coef_w8=aa, coef_nk=bb, rhs=cc)
                )
            for m in (75, 100, 125):
                case = f"{d}-{pct}-{nkp}-{m}"
                r = truth[case]
                y = p * a * F(m, 100) + (1 - p - q) * b + q * n
                for key, v in dict(
                    y0=y0, y1=y, ratio=y / y0, delta=(F(m, 100) - 1) * a, omit_nk_m=(y - (1 - p) * b) / p / a
                ).items():
                    near(v, r[key])
                classify = lambda v: "up" if v > 0 else "down" if v < 0 else "flat"
                demand(
                    classify(y - y0) == r["bulk_sign"]
                    and classify(m - 100) == r["truth"]
                    and classify(y - (1 - p) * b - p * a) == r["omit_nk_sign"],
                    "Truth mismatch",
                )
                # Independent hypothetical measurements of w8 at each time. NK share, B and N exact.
                for epp in (0, 1, 2, 3, 5):
                    e = F(epp, 100)
                    vals_m = [
                        (b + (y - b - q * (n - b)) / (p + u)) / (b + (y0 - b) / (F(1, 10) + v))
                        for u, v in itertools.product((-e, e), repeat=2)
                    ]
                    lo, hi = min(vals_m), max(vals_m)
                    demand(lo <= F(m, 100) <= hi, "Synthetic truth outside its own input range")
                    dec = "up" if lo > 1 else "down" if hi < 1 else "equality" if lo == hi else "unresolved"
                    bounds.append(
                        dict(case=case, donor=d, truth=r["truth"], radius_pp=epp, m_lo=float(lo), m_hi=float(hi), decision=dec)
                    )
    save(out / "conflicts.csv", conflict_rows)
    save(out / "known_background.csv", bounds)
    results = read(out / "intervals.csv")
    demand(
        len(results) == 432 and all(r["end_status"] == r["base_status"] == "panel_incompatible" for r in results),
        "Linear optimization and polygon clipping disagree",
    )
    print("Matched 72 target contrasts and all 432 panel status rows. Verified 24 exact minimal panel conflict sets.")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--raw", type=Path, default=Path("raw"))
    p.add_argument("--out", type=Path, default=Path("rerun"))
    args = p.parse_args()
    run(args.raw, args.out)
