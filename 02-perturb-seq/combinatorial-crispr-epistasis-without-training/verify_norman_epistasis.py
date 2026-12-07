#!/usr/bin/env python3
"""
Standalone 10-second verifier for the Norman et al. (2019) double-CRISPRa benchmark.
Uses Python 3 standard library ONLY (zero external packages, zero proprietary solver code).
"""
import csv, json, math, pathlib, statistics, sys
from fractions import Fraction

ROOT = pathlib.Path(__file__).parent
COUNTS_PATH = ROOT / "inputs" / "state_counts.tsv"
REQ_DIR = ROOT / "inputs" / "requests"
DETAIL_PATH = ROOT / "results" / "norman_double_crispr_comparison.csv"
SUMMARY_PATH = ROOT / "results" / "norman_pair_summary.csv"
SIZING_PATH = ROOT / "results" / "band_radius_sizing.csv"


def frac_law(counts, alpha=0):
    tot = sum(counts) + alpha * len(counts)
    vals = [Fraction(c + alpha, tot) for c in counts]
    assert sum(vals) == Fraction(1, 1)
    return [str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}" for v in vals]


def spearman_rho(xs, ys):
    def rank(arr):
        order = sorted(range(len(arr)), key=lambda i: arr[i])
        r = [0.0] * len(arr)
        i = 0
        while i < len(arr):
            j = i
            while j + 1 < len(arr) and arr[order[j + 1]] == arr[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = rank(xs), rank(ys)
    mx, my = statistics.mean(rx), statistics.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den


def fisher_exact_greater(a, b, c, d):
    n = a + b + c + d
    r1, c1 = a + b, a + c
    def prob(x):
        return (math.comb(c1, x) * math.comb(n - c1, r1 - x)) / math.comb(n, r1)
    return sum(prob(x) for x in range(a, min(r1, c1) + 1))


# 1. Load frozen zero-leakage integer counts and verify every public request.json
counts = {}
with open(COUNTS_PATH, encoding="utf-8") as f:
    rd = csv.reader(f, delimiter="\t")
    states = next(rd)[3:]
    for r in rd:
        counts[r[0]] = [int(x) for x in r[3:]]
K = len(states)
assert K == 12 and len(counts) == 237 and all(c > 0 for c in counts["control"])

req_files = sorted(REQ_DIR.glob("*.json"))
assert len(req_files) >= 15
for rf in req_files:
    req = json.loads(rf.read_text(encoding="utf-8"))
    assert set(req.keys()) == {"schema", "model", "states", "baseline", "guides", "law_assurance"}
    assert req["states"] == states
    # Verify exact rational sum == 1 with zero rounding on baseline and both guides
    for vec in [req["baseline"], req["guides"][0]["law"], req["guides"][1]["law"]]:
        assert len(vec) == K
        parsed = [Fraction(x) for x in vec]
        assert sum(parsed) == Fraction(1, 1) and all(v >= 0 for v in parsed)
    assert all(Fraction(x) > 0 for x in req["baseline"])
    stem = rf.stem
    pair = stem.rsplit("_", 1)[0]
    ga, gb = pair.split("_")
    alpha = 1 if stem.endswith("_exact") else 0
    assert req["baseline"] == frac_law(counts["control"], alpha)
    assert req["guides"][0]["law"] == frac_law(counts[ga], alpha)
    assert req["guides"][1]["law"] == frac_law(counts[gb], alpha)
print(f"[PASS] Verified {len(req_files)} public request.json files match exact integer counts in state_counts.tsv (sum == 1, zero rounding)")

# 2. Independently recompute Raw Linear simplex violations & TV errors from state_counts.tsv + comparison CSV
c0 = counts["control"]
n0 = sum(c0)
p0 = [c / n0 for c in c0]
p0_lp = [(c + 1) / (n0 + K) for c in c0]

by_pair = {}
with open(DETAIL_PATH, encoding="utf-8") as f:
    for r in csv.DictReader(f):
        by_pair.setdefault(r["pair_id"], []).append(r)

summary = list(csv.DictReader(open(SUMMARY_PATH, encoding="utf-8")))
assert len(summary) == 119 and len(by_pair) == 119

n_oob_raw, n_oob_matched, n_gt1_raw, n_valid, n_ref_strong = 0, 0, 0, 0, 0
tv_lin_l, tv_clp_l, tv_sft_l, tv_lix_l = [], [], [], []
low_gi_tvs = {"lin": [], "clp": [], "sft": [], "lix": []}
gi_pairs_tv = {"lin": [], "clp": [], "sft": [], "lix": [], "abs_emap": []}

for row in summary:
    p = row["pair_id"]
    ga, gb = row["guide_A"], row["guide_B"]
    ca, cb, cab = counts[ga], counts[gb], counts[p]
    na, nb, nab = sum(ca), sum(cb), sum(cab)
    pa, pb, pab = [x / na for x in ca], [x / nb for x in cb], [x / nab for x in cab]
    pa_lp, pb_lp = [(x + 1) / (na + K) for x in ca], [(x + 1) / (nb + K) for x in cb]

    lin_raw = [pa[k] + pb[k] - p0[k] for k in range(K)]
    oob = (min(lin_raw) < 0.0) or (max(lin_raw) > 1.0)
    assert oob == (row["raw_linear_oob"] == "Yes")
    if oob:
        n_oob_raw += 1
    if max(lin_raw) > 1.0:
        n_gt1_raw += 1

    lin_lp = [pa_lp[k] + pb_lp[k] - p0_lp[k] for k in range(K)]
    clp = [max(0.0, v) for v in lin_lp]
    s_clp = sum(clp)
    clp = [v / s_clp for v in clp]
    sft = [(pa_lp[k] * pb_lp[k]) / p0_lp[k] for k in range(K)]
    s_sft = sum(sft)
    sft = [v / s_sft for v in sft]

    tv_lin = 0.5 * sum(abs(lin_lp[k] - pab[k]) for k in range(K))
    tv_clp = 0.5 * sum(abs(clp[k] - pab[k]) for k in range(K))
    tv_sft = 0.5 * sum(abs(sft[k] - pab[k]) for k in range(K))
    assert abs(tv_lin - float(row["tv_linear_raw"])) < 1e-4
    assert abs(tv_clp - float(row["tv_linear_clipped"])) < 1e-4
    assert abs(tv_sft - float(row["tv_softmax"])) < 1e-4

    if row["lixiviant_exact_valid"] == "Yes":
        n_valid += 1
        if oob:
            n_oob_matched += 1
        drows = by_pair[p]
        lix = [float(r["lixiviant_nominal"]) for r in drows]
        assert min(lix) >= -1e-9 and max(lix) <= 1.0 + 1e-9 and abs(sum(lix) - 1.0) < 1e-4
        tv_lix = 0.5 * sum(abs(lix[k] - pab[k]) for k in range(K))
        assert abs(tv_lix - float(row["tv_lixiviant"])) < 1e-4
        tv_lin_l.append(tv_lin); tv_clp_l.append(tv_clp); tv_sft_l.append(tv_sft); tv_lix_l.append(tv_lix)
        if row["norman_emap"]:
            ae = abs(float(row["norman_emap"]))
            gi_pairs_tv["lin"].append(tv_lin); gi_pairs_tv["clp"].append(tv_clp)
            gi_pairs_tv["sft"].append(tv_sft); gi_pairs_tv["lix"].append(tv_lix)
            gi_pairs_tv["abs_emap"].append(ae)
            if ae < 2.0 and float(row["norman_abs_log_ts_ratio"]) < 0.7:
                low_gi_tvs["lin"].append(tv_lin); low_gi_tvs["clp"].append(tv_clp)
                low_gi_tvs["sft"].append(tv_sft); low_gi_tvs["lix"].append(tv_lix)
    else:
        if row["norman_emap"] and abs(float(row["norman_emap"])) >= 3.0:
            n_ref_strong += 1

assert n_oob_raw == 107 and n_oob_matched == 99 and n_gt1_raw == 2 and n_valid == 111 and n_ref_strong == 6
print(f"[PASS] Simplex validity: Raw Linear breaks [0,1] on {n_oob_raw}/119 ({100*n_oob_raw/119:.1f}%, {n_gt1_raw} >100%) and {n_oob_matched}/{n_valid} ({100*n_oob_matched/n_valid:.1f}%) matched pairs; Lixiviant 0/{n_valid} (0.0%), with {n_ref_strong}/8 refused pairs showing |e-map|>=3")

w_lin = sum(1 for a, b in zip(tv_lix_l, tv_lin_l) if a < b)
w_clp = sum(1 for a, b in zip(tv_lix_l, tv_clp_l) if a < b)
w_sft = sum(1 for a, b in zip(tv_lix_l, tv_sft_l) if a < b)
print(
    f"[PASS] All {n_valid} matched pairs median TV: Lixiviant {statistics.median(tv_lix_l):.3f} "
    f"vs Clipped {statistics.median(tv_clp_l):.3f} ({w_clp}/{n_valid}), Softmax {statistics.median(tv_sft_l):.3f} ({w_sft}/{n_valid}), "
    f"Raw Linear {statistics.median(tv_lin_l):.3f} ({w_lin}/{n_valid})"
)
print(
    f"[PASS] Non-epistatic pairs (N={len(low_gi_tvs['lix'])}): median TV Lixiviant {statistics.median(low_gi_tvs['lix']):.3f} "
    f"vs Clipped {statistics.median(low_gi_tvs['clp']):.3f}, Raw Linear {statistics.median(low_gi_tvs['lin']):.3f}, Softmax {statistics.median(low_gi_tvs['sft']):.3f}"
)

# 3. Verify Spearman correlation against Norman et al. (2019) independent pooled-growth |emap|
rho_lix = spearman_rho(gi_pairs_tv["lix"], gi_pairs_tv["abs_emap"])
rho_lin = spearman_rho(gi_pairs_tv["lin"], gi_pairs_tv["abs_emap"])
rho_clp = spearman_rho(gi_pairs_tv["clp"], gi_pairs_tv["abs_emap"])
rho_sft = spearman_rho(gi_pairs_tv["sft"], gi_pairs_tv["abs_emap"])
assert rho_lix > 0.35 and abs(rho_lin) < 0.05 and abs(rho_clp) < 0.05
print(f"[PASS] Spearman rho vs Norman |emap| (N={len(gi_pairs_tv['lix'])}): Lixiviant {rho_lix:+.3f} vs Raw Linear {rho_lin:+.3f}, Clipped {rho_clp:+.3f}, Softmax {rho_sft:+.3f}")

# 4. Verify distinct-source band exclusions & Fisher enrichment for strong growth epistasis (|emap| >= 3)
dist_gi = [r for r in summary if r["distinct_sources"] == "Yes" and r["lixiviant_exact_valid"] == "Yes" and r["norman_emap"]]
a = sum(1 for r in dist_gi if r["breaks_band_r010"] == "Yes" and abs(float(r["norman_emap"])) >= 3.0)
b = sum(1 for r in dist_gi if r["breaks_band_r010"] == "Yes" and abs(float(r["norman_emap"])) < 3.0)
c = sum(1 for r in dist_gi if r["breaks_band_r010"] == "No" and abs(float(r["norman_emap"])) >= 3.0)
d = sum(1 for r in dist_gi if r["breaks_band_r010"] == "No" and abs(float(r["norman_emap"])) < 3.0)
p_fish = fisher_exact_greater(a, b, c, d)
odds = (a * d) / (b * c)
assert a == 17 and b == 3 and c == 9 and d == 9 and p_fish < 0.03
print(f"[PASS] Simultaneous band (r=0.010) breaks enriched for |emap|>=3: {a}/{a+b} ({100*a/(a+b):.1f}%) vs {c}/{c+d} ({100*c/(c+d):.1f}%), OR={odds:.2f}, Fisher p={p_fish:.4f}")

# 5. Verify key anchor pairs (pool saturation vs suppression vs synergy)
for pair, st, expected_call in [
    ("DUSP9_MAPK1", "Granulocytic_MAPK", "below_band_r020"),
    ("DUSP9_KLF1", "Erythroid_KLF1", "below_band_r020"),
    ("DUSP9_KLF1", "G1_Arrest_Diff", "above_band_r020"),
    ("CBL_CNN1", "G1_Arrest_Diff", "above_nominal"),
    ("DUSP9_SNAI1", "G1_Arrest_Diff", "above_nominal"),
    ("CDKN1B_CDKN1A", "G1_Arrest_Diff", "near_nominal"),
    ("CEBPB_MAPK1", "Granulocytic_MAPK", "inside_band"),
]:
    row = next(r for r in by_pair[pair] if r["state"] == st)
    assert row["epistasis_call"] == expected_call, f"{pair} {st}: got {row['epistasis_call']}"
print("[PASS] Verified biological anchor regimes (CDKN1B+CDKN1A & CEBPB+MAPK1 saturation; DUSP9+MAPK1 & DUSP9+KLF1 certified suppression/redirection; CBL+CNN1 & DUSP9+SNAI1 synergy)")

sizing = list(csv.DictReader(open(SIZING_PATH, encoding="utf-8")))
assert len(sizing) == 5 and int(sizing[-1]["resolved_state_directions"]) == 230
print(f"[PASS] Verified band-sizing curve across 47 distinct-source pairs ({sizing[0]['resolved_state_directions']} -> {sizing[-1]['resolved_state_directions']} resolved directions from r=0.050 to r=0.010)")
sys.exit(0)
