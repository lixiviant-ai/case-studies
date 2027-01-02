#!/usr/bin/env python3
"""Independent zero-Lixiviant verifier for 'which-enriched-pathways-to-show'.

Recomputes every headline number, denominator, swap, budget curve, 339-mark
upper bound, runner-up enumeration, 65-row mapping sensitivity, full-cover
optima (58/82/152), 18-vs-19 MAGED1 omission, 25 slack-58 panels, tiny greedy
failure control, and choose_labels.py edge controls directly from frozen inputs.

Runs offline using Python 3.10+ standard library only (<60s). Pass --milp to
additionally cross-check with scipy.optimize.milp when SciPy is installed.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path


def assert_true(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def read_table(path: Path) -> list[dict[str, str]]:
    delim = "\t" if path.suffix == ".tsv" else ","
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter=delim))


def set_union(sets: dict[str, set[str]], ids=None) -> set[str]:
    chosen = sets.keys() if ids is None else ids
    out: set[str] = set()
    for tid in chosen:
        out |= sets[tid]
    return out


@lru_cache(maxsize=None)
def hypergeom_upper_tail(N: int, n: int, K: int, k: int) -> Fraction:
    term = math.comb(n, k) * math.comb(N - n, K - k)
    total = term
    for j in range(k, min(n, K)):
        term = term * (n - j) * (K - j) // ((j + 1) * (N - n - K + j + 1))
        total += term
    return Fraction(total, math.comb(N, K))


def bh_adjust(pvals: dict[str, Fraction]) -> dict[str, Fraction]:
    order = sorted(pvals, key=lambda i: (pvals[i], i))
    m = len(order)
    q: dict[str, Fraction] = {}
    running = Fraction(1)
    for rank in range(m, 0, -1):
        tid = order[rank - 1]
        running = min(running, m * pvals[tid] / rank)
        q[tid] = running
    return q


def greedy_order(sets: dict[str, set[str]], limit: int | None = None, pins: tuple[str, ...] = ()) -> list[str]:
    order = list(pins)
    unseen = set_union(sets) - set_union(sets, order)
    while unseen and (limit is None or len(order) < limit):
        pick = min(sets, key=lambda i: (-len(sets[i] & unseen), i))
        order.append(pick)
        unseen -= sets[pick]
    return order


def maximal_bitmasks(sets: dict[str, set[str]]) -> dict[str, int]:
    uniq = {frozenset(sets[i]): i for i in sorted(sets, reverse=True)}
    bits = {g: 1 << idx for idx, g in enumerate(sorted(set_union(sets)))}
    return {
        tid: sum(bits[g] for g in members)
        for members, tid in uniq.items()
        if members and not any(members < other for other in uniq)
    }


def exact_frontier(sets: dict[str, set[str]]) -> list[int]:
    masks = list(maximal_bitmasks(sets).values())
    assert_true(len(masks) == 20, f"expected 20 maximal sets, got {len(masks)}")
    scores = [0] * (len(masks) + 1)

    def dfs(idx: int, used: int, acc: int) -> None:
        if idx == len(masks):
            c = acc.bit_count()
            if c > scores[used]:
                scores[used] = c
            return
        dfs(idx + 1, used, acc)
        dfs(idx + 1, used + 1, acc | masks[idx])

    dfs(0, 0, 0)
    return scores


def exact_pinned_best(sets: dict[str, set[str]], pin: str, slots: int = 10) -> int:
    rem = {tid: genes - sets[pin] for tid, genes in sets.items()}
    masks = maximal_bitmasks(rem)
    best_extra = 0
    for comb in combinations(sorted(masks), slots - 1):
        m = 0
        for tid in comb:
            m |= masks[tid]
        c = m.bit_count()
        if c > best_extra:
            best_extra = c
    return len(sets[pin]) + best_extra


def enumerate_all_min_covers(sets: dict[str, set[str]], omit_gene: str | None = None) -> set[frozenset[str]]:
    support: dict[str, set[str]] = defaultdict(set)
    for tid, members in sets.items():
        for g in members:
            if g != omit_gene:
                support[g].add(tid)
    minimal: list[frozenset[str]] = []
    for clause in sorted({frozenset(s) for s in support.values()}, key=lambda s: (len(s), sorted(s))):
        if not any(prev <= clause for prev in minimal):
            minimal.append(clause)
    forced = frozenset(next(iter(c)) for c in minimal if len(c) == 1)
    best_size = len(sets) + 1
    optima: set[frozenset[str]] = set()

    def search(chosen: frozenset[str]) -> None:
        nonlocal best_size
        if len(chosen) > best_size:
            return
        unmet = next((c for c in minimal if c.isdisjoint(chosen)), None)
        if unmet is None:
            if len(chosen) < best_size:
                best_size = len(chosen)
                optima.clear()
            optima.add(chosen)
            return
        if len(chosen) < best_size:
            for tid in sorted(unmet):
                search(chosen | {tid})

    search(forced)
    req_genes = set(support.keys())
    assert_true(bool(optima) and all(req_genes <= set_union(sets, p) for p in optima), "invalid full cover")
    return optima


def verify_source_digests(root: Path) -> None:
    src_dir = root / "input"
    rows = read_table(root / "sources.csv")
    assert_true(len(rows) >= 10, f"expected >=10 rows in sources.csv, got {len(rows)}")
    for r in rows:
        fpath = src_dir / r["file"]
        digest = hashlib.sha256(fpath.read_bytes()).hexdigest()
        assert_true(digest == r["sha256"], f"SHA-256 mismatch for {r['file']}")


def verify_choose_labels_controls(root: Path) -> None:
    script = root / "choose_labels.py"
    shortlist = root / "results" / "shortlist.csv"
    assert_true(script.is_file() and shortlist.is_file(), "missing choose_labels.py or results/shortlist.csv")

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)

        # 1. Standard 10-slot run
        out1 = tmp / "run1"
        p1 = subprocess.run([sys.executable, "-B", str(script), str(shortlist), "--slots", "10", "--out", str(out1)],
                            capture_output=True, text=True)
        assert_true(p1.returncode == 0, f"choose_labels run1 failed: {p1.stderr}")
        s1 = json.loads((out1 / "summary.json").read_text(encoding="utf-8"))
        assert_true(s1["ranked"]["covered"] == 514 and s1["greedy"]["covered"] == 912 and s1["greedy"]["missed"] == 59,
                    f"unexpected run1 summary: {s1}")

        # 2. Pinned Smooth Muscle Contraction -> 897
        out_pin = tmp / "run_pin"
        p_pin = subprocess.run([sys.executable, "-B", str(script), str(shortlist), "--slots", "10",
                                "--pin", "R-HSA-445355", "--out", str(out_pin)], capture_output=True, text=True)
        assert_true(p_pin.returncode == 0, f"choose_labels pin failed: {p_pin.stderr}")
        s_pin = json.loads((out_pin / "summary.json").read_text(encoding="utf-8"))
        assert_true(s_pin["greedy"]["covered"] == 897, f"expected 897 pinned, got {s_pin}")

        # 3. Overwrite refusal
        p_dup = subprocess.run([sys.executable, "-B", str(script), str(shortlist), "--slots", "10", "--out", str(out1)],
                               capture_output=True, text=True)
        assert_true(p_dup.returncode != 0, "second run to existing --out should fail")

        # 4. Shuffled-row invariance
        lines = shortlist.read_text(encoding="utf-8").splitlines()
        hdr, body = lines[0], lines[1:]
        rng = random.Random(20270101)
        rng.shuffle(body)
        shuf = tmp / "shuffled.csv"
        shuf.write_text("\n".join([hdr] + body) + "\n", encoding="utf-8", newline="\n")
        out_shuf = tmp / "run_shuf"
        p_shuf = subprocess.run([sys.executable, "-B", str(script), str(shuf), "--slots", "10", "--out", str(out_shuf)],
                                capture_output=True, text=True)
        assert_true(p_shuf.returncode == 0, f"shuffled run failed: {p_shuf.stderr}")
        for fn in ("summary.json", "panels.csv", "genes.csv"):
            assert_true((out1 / fn).read_bytes() == (out_shuf / fn).read_bytes(), f"shuffled mismatch in {fn}")

        # 5. Negative controls: duplicate ID, duplicate within-term hit, malformed CSV
        neg_cases = [
            ("dup_id.csv", "id,name,full_bh,active_hits\nA,One,0.01,g1 g2\nA,Two,0.02,g3\n"),
            ("dup_hit.csv", "id,name,full_bh,active_hits\nA,One,0.01,g1 g1 g2\n"),
            ("malformed.csv", "id,name,full_bh,active_hits\nA,One,0.01,\"unclosed\n"),
        ]
        for fname, content in neg_cases:
            cpath = tmp / fname
            cpath.write_text(content, encoding="utf-8", newline="\n")
            cout = tmp / f"out_{fname}"
            pr = subprocess.run([sys.executable, "-B", str(script), str(cpath), "--slots", "1", "--out", str(cout)],
                                capture_output=True, text=True)
            assert_true(pr.returncode != 0 and not cout.exists(), f"negative control {fname} should fail cleanly")

        # 6. Tiny 3-row greedy failure control (5 vs 6)
        tiny = tmp / "tiny.csv"
        tiny.write_text("id,name,full_bh,active_hits\nA,First,0.01,a b c d\nB,Second,0.02,a b e\nC,Third,0.02,c d f\n",
                        encoding="utf-8", newline="\n")
        out_tiny = tmp / "out_tiny"
        pt = subprocess.run([sys.executable, "-B", str(script), str(tiny), "--slots", "2", "--out", str(out_tiny)],
                            capture_output=True, text=True)
        assert_true(pt.returncode == 0, f"tiny control failed: {pt.stderr}")
        stiny = json.loads((out_tiny / "summary.json").read_text(encoding="utf-8"))
        assert_true(stiny["greedy"]["covered"] == 5 and len({"a", "b", "e"} | {"c", "d", "f"}) == 6,
                    f"tiny greedy failure mismatch: {stiny}")


def run_milp_crosscheck(root: Path, winners: set[str], slack58_sets: set[frozenset[str]]) -> None:
    import numpy as np
    import scipy
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csc_matrix, eye, hstack

    def solve_example(fname: str, slots: int | None = None, exclude=(), pin: str | None = None, block=()):
        req = json.loads((root / "examples" / fname).read_text(encoding="utf-8"))
        genes = req["active_genes"]
        members = {t["id"]: set(t["genes"]) for t in req["terms"]}
        labels = list(members)
        n, m = len(genes), len(labels)
        A = csc_matrix([[int(g in members[t]) for t in labels] for g in genes])
        constraints = [LinearConstraint(hstack([A, -eye(n)]), 0, np.inf)]
        size_vec = np.r_[np.ones(m), np.zeros(n)]
        hit_vec = np.r_[np.zeros(m), np.ones(n)]
        target = n - req["unexplained_gene_slack"]
        if slots is None:
            constraints.append(LinearConstraint(hit_vec, target, np.inf))
            obj = size_vec
        else:
            constraints.append(LinearConstraint(size_vec, 0, slots))
            obj = -hit_vec
        if exclude:
            constraints.append(LinearConstraint(np.r_[[int(i in exclude) for i in labels], np.zeros(n)], 0, len(exclude) - 1))
        for pset in block:
            constraints.append(LinearConstraint(np.r_[[int(i in pset) for i in labels], np.zeros(n)], 0, len(pset) - 1))
        if pin:
            constraints.append(LinearConstraint(np.r_[[int(i == pin) for i in labels], np.zeros(n)], 1, 1))
        res = milp(obj, integrality=1, bounds=Bounds(0, 1), constraints=constraints, options={"mip_rel_gap": 0.0})
        assert_true(res.success and res.status == 0 and abs(res.mip_gap) < 1e-10, f"MILP failed on {fname}")
        assert_true(float(np.max(np.abs(np.rint(res.x) - res.x))) < 1e-6, "non-integer MILP solution")
        chosen = {lbl for lbl, x in zip(labels, res.x[:m]) if x > 0.5}
        covered = set().union(*(members[t] for t in chosen))
        if slots is None:
            assert_true(len(covered) >= target and abs(len(chosen) - res.fun) < 1e-6, "inverse MILP check")
        else:
            assert_true(len(chosen) <= slots and abs(len(covered) + res.fun) < 1e-6, "budget MILP check")
        return chosen, len(covered)

    for k, exp in ((9, 884), (10, 912), (11, 930)):
        c, h = solve_example("cover_58.json", slots=k)
        assert_true(h == exp and (k != 10 or c == winners), f"MILP frontier mismatch at k={k}")
    second, h2 = solve_example("cover_58.json", slots=10, exclude=winners)
    assert_true(h2 == 906 and second == (winners - {"R-HSA-397014"}) | {"R-HSA-2682334"}, "MILP runner-up mismatch")
    for pin_id, exp in (("R-HSA-445355", 897), ("R-HSA-1474290", 884), ("R-HSA-193648", 886), ("R-HSA-2682334", 906)):
        _, hp = solve_example("cover_58.json", slots=10, pin=pin_id)
        assert_true(hp == exp, f"MILP pin mismatch for {pin_id}")
    for fname, exp_min in (
        ("cover_58.json", 19),
        ("cover_58_slack_1.json", 18),
        ("cover_58_slack_59.json", 10),
        ("cover_58_slack_58.json", 11),
        ("cover_82.json", 21),
        ("cover_152.json", 38),
    ):
        c, _ = solve_example(fname)
        assert_true(len(c) == exp_min, f"MILP min-size mismatch for {fname}")

    found: list[set[str]] = []
    for _ in range(26):
        c, _ = solve_example("cover_58_slack_58.json", block=found)
        if len(c) > 11:
            break
        assert_true(len(c) == 11 and c not in found, "unexpected slack-58 MILP solution")
        found.append(c)
    assert_true(len(found) == 25 and {frozenset(p) for p in found} == slack58_sets, "MILP 25-panel mismatch")
    print(f"SciPy MILP cross-check PASS (SciPy {scipy.__version__}, NumPy {np.__version__}): 14 checks + 25 slack-58 panels exact.")


def resolve_data_root(arg_root: Path | None) -> Path:
    if arg_root is not None:
        return arg_root.resolve()
    here = Path(__file__).resolve().parent
    if (here / "input" / "batch_full.json").is_file():
        return here
    raise FileNotFoundError("Could not locate input/batch_full.json; pass --data-root <dir>.")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=None, help="Directory containing input/, results/, examples/, choose_labels.py")
    parser.add_argument("--milp", action="store_true", help="Also run optional SciPy scipy.optimize.milp cross-checks")
    args = parser.parse_args()

    t0 = time.perf_counter()
    root = resolve_data_root(args.data_root)
    src = root / "input"

    # 1. Input digest integrity
    verify_source_digests(root)

    # 2. Denominators, hypergeometric tails, exact-fraction BH, nested families 58 <= 82 <= 152
    batch = json.loads((src / "batch_full.json").read_text(encoding="utf-8"))
    paired = {r["id"]: r for r in read_table(src / "paired_terms.csv")}
    ledger = {r["id"]: r for r in read_table(src / "decision_ledger.csv")}
    short_rows = {r["id"]: r for r in read_table(src / "shortlist_58.csv")}

    universe = set(batch["universe"])
    active = set(batch["contrasts"][0])
    terms = {t["id"]: set(t["genes"]) for t in batch["terms"]}
    assert_true(len(universe) == 14001 and len(active) == 3811 and active <= universe, "universe/selected mismatch")
    assert_true(len(terms) == 1564 and terms.keys() == paired.keys() == ledger.keys(), "1564-term family mismatch")

    covered_universe = set_union(terms)
    assert_true(len(covered_universe) == 7642 and len(covered_universe & active) == 2285, "covered background mismatch")
    assert_true(len(active - covered_universe) == 1526, "outside-1564 selected count mismatch")

    hits_all = {tid: genes & active for tid, genes in terms.items()}
    passing: dict[str, set[str]] = {}
    q_by_bg: dict[str, dict[str, Fraction]] = {}
    p_by_bg: dict[str, dict[str, Fraction]] = {}
    for bg_name, N, n in (("covered", 7642, 2285), ("full", 14001, 3811)):
        pvals = {tid: hypergeom_upper_tail(N, n, len(terms[tid]), len(hits_all[tid])) for tid in terms}
        qvals = bh_adjust(pvals)
        p_by_bg[bg_name] = pvals
        q_by_bg[bg_name] = qvals
        for tid in terms:
            assert_true(math.isclose(float(pvals[tid]), float(paired[tid][f"{bg_name}_p"]), rel_tol=2e-11), f"p mismatch {tid}")
            assert_true(math.isclose(float(qvals[tid]), float(paired[tid][f"{bg_name}_bh"]), rel_tol=2e-11), f"BH mismatch {tid}")
        passing[bg_name] = {tid for tid, qv in qvals.items() if qv <= Fraction(1, 20)}

    # Reconcile 136 exploratory settings -> 58 shortlist
    strata_rows = read_table(src / "strata_terms.csv")
    strict_pass = set(terms)
    for r in strata_rows:
        for b in ("1", "2", "4", "8"):
            if Decimal(r[f"bh_{b}"]) > Decimal("0.05"):
                strict_pass.discard(r["id"])
    pass_128 = {tid for tid, r in paired.items() if int(r["full_passing_patterns"]) == 64 and int(r["covered_passing_patterns"]) == 64}
    short_ids = pass_128 & strict_pass
    assert_true(short_ids == set(short_rows) and len(short_ids) == 58, "58-shortlist reconciliation failed")
    assert_true(short_ids <= passing["covered"] <= passing["full"], "nesting 58 <= 82 <= 152 failed")
    assert_true(len(passing["covered"]) == 82 and len(passing["full"]) == 152, "82/152 count mismatch")

    S58 = {tid: hits_all[tid] for tid in sorted(short_ids)}
    U58 = set_union(S58)
    assert_true(len(U58) == 971 and sum(len(v) for v in S58.values()) == 2859, "971 hits / 2859 memberships mismatch")
    assert_true(len((covered_universe & active) - U58) == 1314, "1314 covered-outside-58 mismatch")
    assert_true(1526 + 1314 + 971 == 3811, "selected gene partition mismatch")

    # 3. Ranked 10, genuine 10th-vs-11th tie, 5 swaps, greedy 912
    rank_full = sorted(S58, key=lambda i: (q_by_bg["full"][i], i))
    t10, t11 = rank_full[9], rank_full[10]
    assert_true(t10 == "R-HSA-449147" and t11 == "R-HSA-8948216", "unexpected 10th/11th IDs")
    assert_true(q_by_bg["full"][t10] == q_by_bg["full"][t11] and p_by_bg["full"][t10] < p_by_bg["full"][t11], "10th-vs-11th tie check")

    T_ranked = rank_full[:10]
    T_other_tie = rank_full[:9] + [t11]
    T_cov_bh = sorted(S58, key=lambda i: (q_by_bg["covered"][i], i))[:10]
    greedy_full = greedy_order(S58)
    W_cov = greedy_full[:10]

    assert_true(len(set_union(S58, T_ranked)) == 514, "ranked 514 mismatch")
    assert_true(len(set_union(S58, T_other_tie)) == 436, "other-tie 436 mismatch")
    assert_true(len(set_union(S58, T_cov_bh)) == 351, "covered-BH 351 mismatch")
    assert_true(len(set_union(S58, W_cov)) == 912, "coverage 912 mismatch")

    shared = set(T_ranked) & set(W_cov)
    assert_true(len(shared) == 5 and set_union(S58, shared) == set_union(S58, T_ranked), "5-swap retention failed")
    removed_5 = [tid for tid in T_ranked if tid not in shared]
    for tid in removed_5:
        parents = [p for p in sorted(shared) if S58[tid] <= S58[p]]
        assert_true(len(parents) == 1, f"subset containment failed for {tid}")
    u_rank, u_cov = set_union(S58, T_ranked), set_union(S58, W_cov)
    assert_true(len(u_rank - u_cov) == 0 and len(u_cov - u_rank) == 398 and len(U58 - u_cov) == 59, "514/0/398/59 partition failed")
    assert_true(sum("COL1A1" in S58[t] for t in T_ranked) == 7 and sum("COL1A1" in S58[t] for t in W_cov) == 3, "COL1A1 count failed")

    # 4. Exact budget frontier 1..19 & monotonicity
    best_curve = exact_frontier(S58)
    for k in range(1, 20):
        g_k = len(set_union(S58, greedy_full[:k]))
        assert_true(g_k == best_curve[k], f"greedy != exact optimum at k={k}")
        if k > 1:
            assert_true(best_curve[k] >= best_curve[k - 1], "frontier monotonicity failed")
    assert_true(best_curve[9] == 884 and best_curve[10] == 912 and best_curve[11] == 930 and best_curve[18] == 970 and best_curve[19] == 971,
                "key frontier values mismatch")

    # 5. Exact 339-mark integer upper bound & 85-challenger unique runner-up (906)
    mark_obj = json.loads((src / "ten_marks.json").read_text(encoding="utf-8"))
    weights = mark_obj["weights"]
    assert_true(len(weights) == 971 and set(weights) == U58, "mark universe mismatch")
    assert_true(all(type(v) is int and v in (0, 1) for v in weights.values()) and sum(weights.values()) == 339, "339-mark mismatch")
    mark_counts = {tid: sum(weights[g] for g in genes) for tid, genes in S58.items()}
    assert_true(max(mark_counts.values()) == 28, "mark cap != 28")
    max_cap_terms = {tid for tid, c in mark_counts.items() if c == 28}
    assert_true(max_cap_terms == set(W_cov) == set(mark_obj["optimal_panel"]) and len(max_cap_terms) == 10, "unique 10-term cap check failed")
    assert_true(971 - 339 + 10 * 28 == 912, "912 upper bound mismatch")

    eligible_rivals = sorted(tid for tid, c in mark_counts.items() if c >= 22)
    rivals = []
    for comb in combinations(eligible_rivals, 10):
        if set(comb) == max_cap_terms or sum(28 - mark_counts[t] for t in comb) > 6:
            continue
        rivals.append((len(set_union(S58, comb)), comb))
    rivals.sort(reverse=True)
    assert_true(len(rivals) == 85 and rivals[0][0] == 906 > rivals[1][0], "85-challenger runner-up check failed")
    runner_up = set(rivals[0][1])
    assert_true(max_cap_terms - runner_up == {"R-HSA-397014"} and runner_up - max_cap_terms == {"R-HSA-2682334"}, "runner-up swap mismatch")
    assert_true(len(u_cov - set_union(S58, runner_up)) == 24 and len(set_union(S58, runner_up) - u_cov) == 18, "runner-up 24/18 trade mismatch")
    assert_true([tid for tid, gs in S58.items() if "MYH10" in gs] == ["R-HSA-2682334"], "MYH10 sole carrier mismatch")

    # 6. Four single-pin exact optima
    for pin_id, exp_cov in (("R-HSA-445355", 897), ("R-HSA-1474290", 884), ("R-HSA-193648", 886), ("R-HSA-2682334", 906)):
        g_pin = len(set_union(S58, greedy_order(S58, 10, (pin_id,))))
        e_pin = exact_pinned_best(S58, pin_id, 10)
        assert_true(g_pin == e_pin == exp_cov, f"pin {pin_id} mismatch: greedy={g_pin} exact={e_pin} exp={exp_cov}")

    # 7. 65-row mapping sensitivity (136 upstream settings -> 32 distinct unions)
    choices = [(r["choice_0"], r["choice_1"]) for r in read_table(src / "choices.csv")]
    fixed = active - {g for pair in choices for g in pair}
    assert_true(len(fixed) == 3805 and len(choices) == 6, "choices partition failed")
    missing_59 = U58 - u_cov
    distinct_unions = set()
    sens_rows = 0
    total_settings = 0
    min_score, max_score = 10**9, 0

    def check_config(selected_set: set[str], weight_settings: int) -> None:
        nonlocal sens_rows, total_settings, min_score, max_score
        alt = {tid: terms[tid] & selected_set for tid in S58}
        u_alt = set_union(alt)
        c_alt = set_union(alt, W_cov)
        added = u_alt - U58
        removed = U58 - u_alt
        assert_true(removed <= {"RUNX1", "PLCB1", "PLCG2", "CACNA1C"} and added <= {"MCL1"}, "unexpected membership diff")
        assert_true(u_alt - c_alt == missing_59, "omitted 59 changed in sensitivity config")
        assert_true(len(c_alt) > 906 + len(added), "uniqueness bound violated in sensitivity config")
        assert_true(set(greedy_order(alt, 10)) == set(W_cov), "greedy did not recover winning 10")
        distinct_unions.add(frozenset(u_alt))
        sens_rows += 1
        total_settings += weight_settings
        min_score = min(min_score, len(c_alt))
        max_score = max(max_score, len(c_alt))

    for r in read_table(src / "patterns.csv"):
        bits = r["pattern"][1:]
        sel = fixed | {pair[int(b)] for pair, b in zip(choices, bits)}
        check_config(sel, 2)
    strict_genes = {r["entity_id"] for r in read_table(src / "bands.tsv")}
    assert_true(len(strict_genes) == 13837 and len(strict_genes & active) == 3790, "one-to-one universe mismatch")
    check_config(active & strict_genes, 8)
    assert_true(sens_rows == 65 and total_settings == 136 and len(distinct_unions) == 32, "65/136/32 sensitivity count mismatch")
    assert_true(min_score == 908 and max_score == 913, f"sensitivity score range mismatch: {min_score}..{max_score}")

    # 8. Full covers across 58, 82, 152 & subset monotonicity
    family_expectations = {
        58: (short_ids, 971, 19, 2, 18, 2, 38),
        82: (passing["covered"], 1029, 21, 6, 19, 5, 58),
        152: (passing["full"], 1264, 38, 24, 34, 9, 109),
    }
    prev_hits, prev_min = 0, 0
    for fam_n, (fam_ids, exp_hits, exp_k, exp_opt, exp_alw, exp_some, exp_nev) in family_expectations.items():
        fsets = {tid: hits_all[tid] for tid in sorted(fam_ids)}
        f_union = set_union(fsets)
        optima = enumerate_all_min_covers(fsets)
        k_min = len(next(iter(optima)))
        always = set.intersection(*(set(p) for p in optima))
        used = set.union(*(set(p) for p in optima))
        assert_true(
            (len(f_union), k_min, len(optima), len(always), len(used - always), fam_n - len(used))
            == (exp_hits, exp_k, exp_opt, exp_alw, exp_some, exp_nev),
            f"full-cover mismatch for family {fam_n}",
        )
        assert_true(len(f_union) >= prev_hits and k_min >= prev_min, "family monotonicity failed")
        prev_hits, prev_min = len(f_union), k_min

    # Infection twin pair + 8 exclusive symbols
    twins = {"R-HSA-9658195", "R-HSA-9824443"}
    assert_true(S58["R-HSA-9658195"] == S58["R-HSA-9824443"] and len(S58["R-HSA-9658195"]) == 57, "infection twin mismatch")
    excl_8 = U58 - set_union(S58, set(S58) - twins)
    assert_true(excl_8 == {"CD163", "DVL2", "ENTPD1", "FCGR2A", "GGT5", "MYO1C", "NT5E", "PLK2"}, "8 exclusive symbols mismatch")

    # 9. One-omission check: 18 vs 19 (MAGED1 sole miss, R-HSA-193648 sole carrier)
    pool_1: set[frozenset[str]] = set()
    for g in sorted(U58):
        pool_1.update(enumerate_all_min_covers(S58, omit_gene=g))
    min_s1 = min(len(p) for p in pool_1)
    opt_s1 = [p for p in pool_1 if len(p) == min_s1]
    assert_true(min_s1 == 18 and len(opt_s1) == 2 and all(U58 - set_union(S58, p) == {"MAGED1"} for p in opt_s1), "18-vs-19 MAGED1 check failed")
    assert_true([tid for tid, gs in S58.items() if "MAGED1" in gs] == ["R-HSA-193648"], "MAGED1 sole carrier mismatch")

    # 10. Exhaustive slack-58 (>=913 hits) 25 minimum 11-pathway panels
    deficit = {tid: 28 - mark_counts[tid] for tid in S58}
    ordered_ids = sorted(S58, key=lambda i: (deficit[i], i))
    tested_58 = 0
    valid_58: list[tuple[int, frozenset[str]]] = []

    def visit_58(start: int, picked: list[str], room: int) -> None:
        nonlocal tested_58
        left = 11 - len(picked)
        if left == 0:
            tested_58 += 1
            cov = len(set_union(S58, picked))
            if cov >= 913:
                valid_58.append((cov, frozenset(picked)))
            return
        for pos in range(start, len(ordered_ids) - left + 1):
            tid = ordered_ids[pos]
            if left * deficit[tid] > room:
                break
            visit_58(pos + 1, picked + [tid], room - deficit[tid])

    visit_58(0, [], 27)
    assert_true(tested_58 == 20856 and len(valid_58) == 25, f"slack-58 check failed: tested={tested_58}, valid={len(valid_58)}")
    s58_core = set.intersection(*(set(p) for _, p in valid_58))
    s58_used = set.union(*(set(p) for _, p in valid_58))
    scores_58 = [c for c, _ in valid_58]
    assert_true(len(s58_core) == 8 and len(s58_used) == 25 and min(scores_58) == 913 and max(scores_58) == 930, "slack-58 scope mismatch")

    # 11. choose_labels.py CLI & edge controls + tiny 5-vs-6 failure control
    verify_choose_labels_controls(root)

    # 12. Optional SciPy MILP cross-check
    if args.milp:
        run_milp_crosscheck(root, max_cap_terms, {p for _, p in valid_58})

    elapsed = time.perf_counter() - t0
    print("PASS: 10/10 input SHA-256 digests, 1564 exact hypergeometric/BH checks, nesting 58<=82<=152 verified.")
    print("PASS: 10-slot ranked=514 (alt tie=436, covered-BH=351) vs optimal=912/971 (93.9%, 5 swaps, 0 lost, +398 gained, 59 omitted); 339-mark unique opt & 85-rival runner-up=906 (MYH10).")
    print(f"PASS: 65-row sensitivity (136 settings, 32 distinct unions, 908..913, same 59 omitted); full covers 58->19(2), 82->21(6), 152->38(24); slack-1=18(MAGED1); slack-58=25 panels(913..930); tiny control 5 vs 6; choose_labels edge controls OK ({elapsed:.2f}s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
