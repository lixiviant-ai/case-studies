"""Exploratory checks for the four-profile tutorial. Standard library, no API calls."""
import argparse
import csv
import gzip
import hashlib
from decimal import Decimal as D
from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm, log2
from pathlib import Path
from statistics import mean, median

from boundary import box, pilot

ROOT = Path(__file__).resolve().parent


def read(p, delim=","):
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter=delim))


def save(p, r):
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(r[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(r)


def need(t, msg):
    if not t:
        raise ValueError(msg)


def uncertainty(out):
    a, b, s, y, cut = pilot()
    p, q = Q(".12"), Q(".28")
    threshold = (q * (s - b) - p * (y - b)) / (q * s + p * y)
    rows = []
    for err in (Q(0), Q("0.01"), threshold, Q("0.02")):
        y0 = (s * (1 - err), s * (1 + err))
        y1 = (y * (1 - err), y * (1 + err))
        r = box(y0, y1, (Q(".08"), p), (q, Q(".32")), (b, b))
        # Independent monotone-endpoint calculation with the same common background.
        lower = (b + (y1[0] - b) / Q(".32")) / (b + (y0[1] - b) / Q(".08"))
        upper = (b + (y1[1] - b) / q) / (b + (y0[0] - b) / p)
        need(lower == r["lo"][0] and upper == r["hi"][0], "Box check")
        if err == threshold:
            need(upper == 1, "Threshold equality")
        rows.append(dict(reading_error_percent=float(100 * err), lo=float(lower), hi=float(upper), decision=r["state"]))
    save(out / "reading_ranges.csv", rows)
    print("Reading error boundary (%)", float(100 * threshold))


def count_check(out):
    c = ROOT / "count_example"
    raw = read(c / "counts.tsv", "\t")
    sig = read(c / "signature.tsv", "\t")
    meta = read(c / "metadata.tsv", "\t")
    need([r["gene_id"] for r in raw] == [r["gene_id"] for r in sig] and len(raw) == 256, "ID alignment")
    need(raw[0]["gene_id"] == "SYN_MARK" and raw[1]["gene_id"] == "SYN_001", "Focal rows")
    a = [int(r["type_A"]) for r in sig]
    b = [int(r["type_B"]) for r in sig]
    d = [x - y for x, y in zip(a, b)]
    need(sum(d) == 0 and min(a + b) > 0 and d[:2] == [536, -536], "Synthetic signature")
    depth = 1000000
    rows = []
    for n in (0, 1, 2):
        g = range(n, len(raw))
        q = {}
        yh = {}
        obs = {}
        for col in meta:
            s = col["sample_id"]
            y = [int(r[s]) for r in raw]
            need(sum(y) == depth, "Invalid library size")
            # Depth fixed by the simulation. No observed excluded gene enters this dot product.
            q[s] = Q(sum(d[j] * (y[j] * sum(b) - depth * b[j]) for j in g), depth * sum(d[j] ** 2 for j in g))
            need(0 < q[s] < 1, "Outside [0,1]")
            yh[s] = Q(depth, sum(b)) * (b[0] + q[s] * d[0])
            obs[s] = y[0]

        def groups(dic):
            return [mean([dic[row["sample_id"]] for row in meta if row["condition"] == label]) for label in ("control", "comparison")]

        q0, q1 = groups(q)
        h0, h1 = groups(yh)
        z0, z1 = groups(obs)
        rows.append(
            dict(
                omitted=["none", "SYN_MARK", "SYN_MARK and SYN_001"][n],
                n_fit_rows=len(raw) - n,
                mean_q0=float(q0),
                mean_q1=float(q1),
                pred0=float(h0),
                pred1=float(h1),
                predicted_log2_ratio=log2(h1 / h0),
                observed_log2_ratio=log2(z1 / z0),
            )
        )
    save(out / "marker_exclusion.csv", rows)
    print("Count fit sensitivity (log2 ratios)", [round(r["predicted_log2_ratio"], 6) for r in rows])


def integer_row(a, b, c):
    m = lcm(a.denominator, b.denominator, c.denominator)
    return (int(m * a), int(m * b), int(m * c))


def minimum_drop(by_gene):
    # Maximize the number of genes satisfying both inequalities, including all boundaries.
    # The closed feasible polygon for a largest such subset has at least one vertex.
    lines = [(1, 0, 0), (0, 1, 0), (1, 1, 1)] + [v for vv in by_gene.values() for v in vv]
    opt = len(by_gene) + 1
    choices = {}
    for (a, b, c), (d, e, f) in combinations(lines, 2):
        z = a * e - b * d
        if not z:
            continue
        x = c * e - b * f
        y = a * f - c * d
        if z < 0:
            x, y, z = -x, -y, -z
        if x < 0 or y < 0 or x + y > z:
            continue
        miss = tuple(g for g, rows in by_gene.items() if any(l * x + m * y > r * z for l, m, r in rows))
        if len(miss) < opt:
            opt = len(miss)
            choices = {}
        if len(miss) == opt:
            choices.setdefault(miss, (Q(x, z), Q(y, z)))
    return opt, choices


def reference_check(p, out):
    spec = read(ROOT / "sources.csv")[1]
    need(hashlib.sha256(p.read_bytes()).hexdigest() == spec["sha256"], "GEO release changed")
    panel = read(ROOT / "results" / "panel.csv")
    donors = sorted({x["donor"] for x in panel})
    genes = {x["gene"] for x in panel} | {"ENSG00000153563.15"}
    with gzip.open(p, "rt", encoding="utf-8") as f:
        it = csv.reader(f, delimiter="\t")
        names = next(it)[1:]
        totals = [D(0) for _ in names]
        kept = {}
        for rec in it:
            if not rec[0].startswith("ENSG"):
                continue
            vals = [D(t) for t in rec[1:]]
            totals = [x + y for x, y in zip(totals, vals)]
            if rec[0] in genes:
                kept[rec[0]] = vals
    values = {g: {key: Q(x) / Q(t) * 1000000 for key, x, t in zip(names, row, totals)} for g, row in kept.items()}

    def profiles(g, person):
        return [values[g][person + "_" + type_] for type_ in ["CD8_naive", "CD4_naive", "NK"]]

    rows = []
    for d in donors:
        assigned = [e["gene"] for e in panel if e["donor"] == d]
        need(len(set(assigned)) == 24, "Missing marker")
        for wh, nh in product((10, 20, 30), (0, 10)):
            w = Q(wh, 100)
            n = Q(nh, 100)
            cones = {}
            for g in assigned:
                x, y, z = profiles(g, d)
                obs = x * w + y * (1 - w - n) + z * n
                train = list(zip(*(profiles(g, other) for other in donors if other != d)))
                lo = [max(Q(0), min(v) - max(v) / 4) for v in train]
                hi = [min(Q(1000000), max(v) * Q(5, 4)) for v in train]
                cones[g] = (
                    integer_row(lo[0] - lo[1], lo[2] - lo[1], obs - lo[1]),
                    integer_row(hi[1] - hi[0], hi[1] - hi[2], hi[1] - obs),
                )
            m, choices = minimum_drop(cones)
            need(m > 0, "Unexpected feasible unmodified panel")
            req = set.intersection(*map(set, choices))
            omit = sorted(choices)[0]
            a, b = choices[omit]
            rows.append(
                dict(
                    donor=d,
                    cd8_pct=wh,
                    nk_pct=nh,
                    min_genes_excluded=m,
                    optimal_exclusion_sets=len(choices),
                    excluded_in_all="|".join(sorted(req)),
                    one_exclusion_set="|".join(omit),
                    feasible_cd8_after=str(a),
                    feasible_nk_after=str(b),
                )
            )
    save(out / "panel_distance.csv", rows)
    print("Minimum excluded genes out of 24 at padding .25, all three populations")
    for d in donors:
        print(d, [r["min_genes_excluded"] for r in rows if r["donor"] == d])
    t = values["ENSG00000153563.15"]
    types = sorted(
        set.intersection(
            *[{k.split("_", 1)[1] for k in names if k.startswith(d + "_") and not k.endswith("_PBMC")} for d in donors]
        )
    )
    need(len(types) == 28, "Type intersection")
    checks = []
    for row in read(ROOT / "results" / "pbmc_check.csv"):
        s = row["sample"]
        train = [d for d in donors if d != s.split("_")[0]]
        actual = float(t[s])
        uniform = float(mean([t[d + "_" + k] for k in types for d in train]))
        need(abs(actual - float(row["observed"])) < 1e-6 and len(train) == int(row["n_train"]), "PBMC mismatch")
        fitted = float(row["predicted"])
        checks.append(
            dict(
                sample=s,
                observed=actual,
                nnls=fitted,
                uniform=uniform,
                abs_err_nnls=abs(fitted - actual),
                abs_err_uniform=abs(uniform - actual),
            )
        )
    save(out / "pbmc_context.csv", checks)
    print(
        "Observed, NNLS abs error, equal-weight abs error (medians)",
        [median([r[k] for r in checks]) for k in ("observed", "abs_err_nnls", "abs_err_uniform")],
    )
    print("Equal-weight prediction closer in", sum(r["abs_err_uniform"] < r["abs_err_nnls"] for r in checks), "of", len(checks))


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--raw", type=Path, help="Directory with the pinned compressed GEO file")
    arg.add_argument("--out", type=Path, default=Path("new_checks"))
    args = arg.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    uncertainty(args.out)
    count_check(args.out)
    if args.raw:
        reference_check(args.raw / read(ROOT / "sources.csv")[1]["filename"], args.out)
