"""Offline verification of the shipped tables, exact pilot, detection limits and synthetic files."""
import csv
import hashlib
import itertools
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

from boundary import box, cd8share, pilot

root = Path(__file__).resolve().parent
out = Path(sys.argv[1]) if sys.argv[1:] else root / "results"


def ok(cond, msg):
    if not cond:
        raise ValueError(msg)


def near(a, b):
    ok(math.isclose(float(a), float(b), rel_tol=1e-8, abs_tol=2e-7), (a, b))


def read(p, sep=","):
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter=sep))


def result(name):
    return read(out / (name + ".csv"))


def sig(x):
    return "up" if x > 1e-7 else "down" if x < -1e-7 else "flat"


def num(rows, field):
    return [float(r[field]) for r in rows]


def tuple2(x):
    return x, x


if (root / "SHA256SUMS.txt").exists() and not sys.argv[1:]:
    for line in (root / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        sha, path = line.split("  ", 1)
        ok(hashlib.sha256((root / path).read_bytes()).hexdigest() == sha, "Modified file " + path)

a, b, y0, y1, q = pilot()
(s,) = read(root / "pilot/signature.csv")
ok(a == Q(s["cd8"]) and b == Q(s["cd4"]), "Signature precision")
near(q, ".224721315697044117")
near(y1 / y0, 2.202529671209792)
for r in read(root / "pilot/sprint_mixtures.csv"):
    w = Q(r["final_cd8_weight"])
    near(y1, w * a * Q(r["cd8_marker_multiplier"]) + (1 - w) * b)
    near(y1, r["bulk_end"])
cut = (y1 - b) / (y0 - b)
crit = (Q(".3") - Q(".1") * cut) / (1 + cut)
near(crit, 0.02318255090256803)
for e, state in ((Q(".02"), "decrease"), (Q(".03"), "unresolved"), (crit, "unresolved")):
    r = box(tuple2(y0), tuple2(y1), (Q(".1") - e, Q(".1") + e), (Q(".3") - e, Q(".3") + e), tuple2(b))
    ok(r["state"] == state, "Decision error")
    if e == crit:
        ok(r["hi"][0] == 1, "Strict boundary")
ok(cd8share(Q(".2"), Q("1.2")) > q > cd8share(Q(".2"), Q("1")), "Yield")
for bad in ((0, 1), (1, 0), (Q(".9"), 2)):
    try:
        box((2, 2), (3, 3), bad, (1, 1), (1, 1))
    except ValueError:
        continue
    raise ValueError("Accepted invalid weights")

p = {r["donor"]: r for r in result("profiles")}
ok(set(p) == {"9JD4", "925L", "G4YW", "DZQV"}, "Profile IDs")
near(p["925L"]["nk_break"], 0.0198639622452)
near(p["925L"]["assuming_no_nk"], 1.061969504613)
truth = {r["case"]: r for r in result("truth")}
ok(
    set(truth) == {f"{d}-{w}-{n}-{m}" for d, w, n, m in itertools.product(p, [10, 20, 30], [0, 10], [75, 100, 125])},
    "Case IDs",
)
for c, r in truth.items():
    A, B, N = [float(p[r["donor"]][i]) for i in ("cd8", "cd4", "nk")]
    w, n, m = [float(r[i]) for i in ("w8", "nk", "m")]
    y = w * m * A + n * N + (1 - w - n) * B
    near(y, r["y1"])
    near(y / float(r["y0"]), r["ratio"])
    near((y - (1 - w) * B) / (w * A), r["omit_nk_m"])
    ok(sig(m - 1) == r["truth"] and sig(y - float(r["y0"])) == r["bulk_sign"], "Truth sign")
ok(sum(r["bulk_sign"] == "up" and r["truth"] == "down" for r in truth.values()) == 17, "Bulk tally")
ok(sum(r["bulk_sign"] == "up" and r["truth"] == "flat" for r in truth.values()) == 20, "Flat tally")
ok(sum(r["omit_nk_sign"] == "up" and r["truth"] == "down" for r in truth.values()) == 1, "Omission")

bb = result("known_background")
for e, k in [(0, 48), (1, 48), (2, 16), (3, 0), (5, 0)]:
    rows = [r for r in bb if int(r["radius_pp"]) == e]
    ok(len(rows) == 72 and {r["case"] for r in rows} == set(truth), "Missing radius case")
    ok(sum(r["decision"] in ("up", "down") for r in rows) == k, "Resolved contrasts")
    for r in rows:
        m = float(truth[r["case"]]["m"])
        lo, hi = float(r["m_lo"]), float(r["m_hi"])
        ok(lo - 1e-8 <= m <= hi + 1e-8, "Conditional bound misses constructed truth")
        if r["decision"] in ("up", "down"):
            ok(r["decision"] == r["truth"], "Wrong conditional sign")

fits = result("points")
for model, method, good, undef, large in [
    ("2", "simplex", 36, 12, 2),
    ("3", "simplex", 36, 12, 1),
    ("2", "nnls", 40, 0, 12),
    ("3", "nnls", 41, 0, 13),
]:
    rows = [r for r in fits if r["model"] == model and r["method"] == method]
    ok(len(rows) == 72 and {r["case"] for r in rows} == set(truth), "Incomplete fit")
    moving = [r for r in rows if r["truth"] != "flat"]
    stable = [r for r in rows if r["truth"] == "flat"]
    ok(sum(r["point_sign"] == r["truth"] for r in moving) == good, "Sign accuracy")
    ok(sum(r["point_sign"] == "undefined" for r in moving) == undef, "Unresolved")
    ok(sum(abs(float(r["x1"]) / float(r["x0"]) - 1) > 0.1 for r in stable if r["x0"] and r["x1"]) == large, "Flat stress")
    for r in rows:
        ok(r["point_sign"] == (sig(float(r["x1"]) - float(r["x0"])) if r["x0"] and r["x1"] else "undefined"), "Point sign")
    # Non-target fits must be invariant across the three imposed CD8A changes.
    for _, group in itertools.groupby(sorted(rows, key=lambda r: r["case"].rsplit("-", 1)[0]), key=lambda r: r["case"].rsplit("-", 1)[0]):
        g = list(group)
        ok(len(g) == 3 and max(num(g, "fitted1")) - min(num(g, "fitted1")) < 1e-10, "Target leakage")

intervals = result("intervals")
ok(len(intervals) == 432 and all(r["decision"] == "incompatible" for r in intervals), "Status")
ok(len(result("pbmc_check")) == 13 and sum(int(r["n_train"]) == 3 for r in result("pbmc_check")) == 4, "PBMC overlap")
for row in result("pbmc_check"):
    near(float(row["predicted"]) - float(row["observed"]), row["error_pred_minus_obs"])
conf = result("conflicts")
ok(len(set((r["donor"], r["w8_pct"], r["nk_pct"]) for r in conf)) == 24, "Conflicts")
(r,) = [r for r in conf if (r["donor"], r["w8_pct"], r["nk_pct"]) == ("DZQV", "10", "0")]
ok(Q(r["coef_w8"]) >= 0 and Q(r["coef_nk"]) >= 0 and Q(r["rhs"]) < 0, "Single-gene panel conflict")

c = root / "count_example"
s = read(c / "signature.tsv", "\t")
ct = read(c / "counts.tsv", "\t")
meta = read(c / "metadata.tsv", "\t")
latent = read(c / "latent_truth_DO_NOT_SUBMIT.tsv", "\t")
ok(len(s) == len(ct) == 256 and len(meta) == 12 and len(latent) == 24, "Count inputs")
ok([r["gene_id"] for r in ct] == [r["gene_id"] for r in s] and len(set(r["gene_id"] for r in s)) == 256, "Gene alignment")
for row in meta:
    name = row["sample_id"]
    v = [int(r[name]) for r in ct]
    ok(min(v) >= 0 and sum(v) == 1_000_000, "Synthetic counts")
    histories = [h for h in latent if h["sample_id"] == name]
    ok(len(histories) == (1 if name.startswith("C") else 3), "Latent histories")
    for gene in s:
        x, y = Q(gene["type_A"]), Q(gene["type_B"])
        seen = set()
        for h in histories:
            end = y + (x - y) * Q(h["t"])
            w = Q(h["rna_share_A"])
            ok(end > 0 and 0 < w < 1, "Synthetic domain")
            seen.add(w * end + (1 - w) * y)
        ok(len(seen) == 1, "Different expected vectors")

print("PASS | exact pilot, 72 digital contrasts, 360 uncertainty scenarios, 288 point fits, 432 incompatibilities, 13 PBMC checks and 256 synthetic genes")
print("This checks supplied tables offline. Run study.py and crosscheck.py for raw-source verification.")
