"""Exact, offline display audit. Python 3.10+ standard library. No API calls."""
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache, reduce
from hashlib import sha256
from itertools import combinations
from math import comb
from operator import or_
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import csv
import json

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "input"
MUSCLE, NEURAL, SMOOTH = "R-HSA-397014", "R-HSA-112316", "R-HSA-445355"
JNK, EPH = "R-HSA-193648", "R-HSA-2682334"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(file):
    with file.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def write(file, header, rows):
    with file.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def join(items):
    return " ".join(sorted(items))


def union(S, ids=None):
    return set().union(*(S[i] for i in (S if ids is None else ids)))


@lru_cache(None)
def tail(N, n, K, k):
    # Exact over-representation tail under uniform sampling without replacement.
    m = comb(n, k) * comb(N - n, K - k)
    total = m
    for j in range(k, min(n, K)):
        m = m * (n - j) * (K - j) // ((j + 1) * (N - n - K + j + 1))
        total += m
    return Fraction(total, comb(N, K))


def source():
    for row in read(ROOT / "sources.csv"):
        check(sha256((SRC / row["file"]).read_bytes()).hexdigest() == row["sha256"], row["file"])
    batch = json.loads((SRC / "batch_full.json").read_text(encoding="utf-8"))
    active, universe = set(batch["contrasts"][0]), set(batch["universe"])
    terms = {t["id"]: set(t["genes"]) for t in batch["terms"]}
    data = {r["id"]: r for r in read(SRC / "paired_terms.csv")}
    check(len(terms) == len(batch["terms"]) == 1564 and terms.keys() == data.keys(), "family")
    covered = union(terms)
    check(len(active) == 3811 and len(universe) == 14001 and active <= universe, "selected")
    check(covered <= universe and len(covered) == 7642 and len(covered & active) == 2285, "projection")
    hits = {i: t & active for i, t in terms.items()}
    for i in data:
        check(len(hits[i]) == int(data[i]["k"]) and len(terms[i]) == int(data[i]["K"]), i)
    # Use the archived eligibility decision for the intersection of the 136 settings.
    families = {58: {r["id"] for r in read(SRC / "shortlist_58.csv")}}
    q = {}
    for label, pool, size in [("full_bh", universe, 152), ("covered_bh", covered, 82)]:
        p = {i: tail(len(pool), len(pool & active), len(terms[i]), len(hits[i])) for i in data}
        order = sorted(p, key=lambda i: (p[i], i))
        best = Fraction(1)
        adj = {}
        for rank in range(len(order), 0, -1):
            i = order[rank - 1]
            best = min(best, p[i] * len(order) / rank)
            adj[i] = best
            saved = Fraction(Decimal(data[i][label]))
            check(abs(best - saved) <= best / 10**10, label + " " + i)
        q[label] = adj
        families[size] = {i for i in adj if adj[i] <= Fraction(1, 20)}
    check(families[58] < families[82] < families[152], "nesting")
    for n in families:
        check(len(families[n]) == n, "size")
    return data, hits, families, q


def cases(hits, families, q):
    for n in [58, 82, 152]:
        S = {i: hits[i] for i in sorted(families[n])}
        col = "covered_bh" if n == 82 else "full_bh"
        rank = sorted(S, key=lambda i: (q[col][i], i))
        yield n, S, col, rank


def greedy(S, k, pins=()):
    chosen = list(pins)
    while len(chosen) < k:
        unseen = union(S) - union(S, chosen)
        if not unseen:
            break
        chosen.append(min(S.keys() - set(chosen), key=lambda i: (-len(S[i] & unseen), i)))
    return chosen


def bound(S, must, sparse, k, target):
    """All ID panels that can reach target, with an integer upper bound.

    For any feasible union V containing must, 2|V| = sum_V w + sum_V(2-w).
    The second sum is at most sum_all(2-w), since all omitted terms are
    nonnegative. The first is bounded by the sum of the chosen row loads,
    each at most cap, because w is nonnegative. Deficits prune only panels
    that cannot reach the target. Exact unions are scored at the leaves.
    """
    genes = union(S)
    check(set(sparse) <= genes and must <= genes, "weight symbols")
    w = {g: sparse.get(g, 0) for g in genes}
    check(all(type(v) is int and v >= 0 and (v <= 2 or g in must)
              for g, v in w.items()), "bad weight")
    loads = {i: sum(w[g] for g in row) for i, row in S.items()}
    cap = max(loads.values())
    offset = sum(2 - v for v in w.values())
    upper2 = offset + k * cap
    check(cap > 0 and upper2 >= 2 * target, "invalid bound")
    check(upper2 - cap < 2 * target, "smaller panels require separate search")
    d = {i: cap - v for i, v in loads.items()}
    order = sorted(S, key=lambda i: (d[i], i))
    bits = {g: 1 << j for j, g in enumerate(sorted(genes))}
    mask = {i: sum(bits[g] for g in row) for i, row in S.items()}
    required = sum(bits[g] for g in must)
    passed = []

    def visit(j, p, left, budget, seen):
        if not left:
            if seen.bit_count() >= target and required & seen == required:
                passed.append((seen.bit_count(), tuple(sorted(p))))
            return
        for a in range(j, len(order) - left + 1):
            i = order[a]
            if d[i] * left > budget:
                break
            visit(a + 1, p + (i,), left - 1, budget - d[i], seen | mask[i])

    visit(0, (), k, upper2 - 2 * target, 0)
    return cap, offset, upper2, sorted(passed, key=lambda t: (-t[0], t[1]))


def pinned_values(S, pins, required, slots):
    """Return max hits with pins, and max hits with pins + all required.

    Discard duplicate and strictly contained residual sets for values only.
    Replacing a row by a superset preserves any positive inclusion constraint.
    This does not justify enumerating label identities from the reduced sets.
    """
    base = union(S, pins)
    unique = set(frozenset(v - base) for v in S.values())
    maximal = [s for s in unique if s and not any(s < t for t in unique)]
    b = {g: 1 << j for j, g in enumerate(sorted(union(S) - base))}
    masks = sorted(sum(b[g] for g in v) for v in maximal)
    must = sum(b[g] for g in required - base)
    free = min(slots - len(pins), len(masks))
    check(0 <= free, "too many pins")
    best = safe = -1
    for p in combinations(masks, free):
        m = reduce(or_, p, 0)
        score = len(base) + m.bit_count()
        if score > best:
            best = score
        if score > safe and m & must == must:
            safe = score
    return best, safe, len(masks), comb(len(masks), free)


def extended(out, data, hits, families, q, weight_table):
    stats, winners, ledger = [], [], []
    free_panels, protected_panels, ranked = {}, {}, {}
    for n, S, col, order in cases(hits, families, q):
        B = order[:10]
        H = union(S, B)
        ranked[n] = B
        G = set(greedy(S, 10))
        outputs = {}
        for kind, must, target in [
            ("free", set(), {58: 912, 82: 954, 152: 956}[n]),
            ("keep_ranked_hits", H, {58: 912, 82: 932, 152: 932}[n]),
        ]:
            cap, offset, upper2, panels = bound(S, must, weight_table[str(n)][kind], 10, target)
            check(upper2 // 2 == target and panels and all(k == target for k, _ in panels), "value")
            check(len(panels) == (2 if n == 152 and kind == "free" else 1), "all tied maxima")
            check(len({frozenset(union(S, p)) for k, p in panels}) == 1, "distinct unions")
            hitset = union(S, panels[0][1])
            outputs[kind] = hitset
            for k, p in panels:
                winners.append([n, kind, k, join(p), join(H - hitset), join(hitset - H)])
            stats.append([n, col, len(union(S)), len(H), kind, target, len(hitset - H),
                          len(H - hitset), len(panels), cap, offset, upper2, join(B)])
            if kind == "free":
                check(tuple(sorted(G)) in [p for _, p in panels], "greedy panel")
                free_panels[n] = G
            else:
                C = set(greedy(S, 10, [MUSCLE]))
                check(C == set(panels[0][1]), "protected panel")
                protected_panels[n] = C
        lost = H - outputs["free"]
        check(len(lost) == {58: 0, 82: 17, 152: 22}[n], "ranked losses")
        if n == 152:
            check(lost <= S[MUSCLE] and len(lost & S[SMOOTH]) == 9, "muscle membership")
            check({"TPM1", "TPM2", "CALD1"} <= lost, "examples")
        for g in sorted(union(S)):
            ledger.append([n, g, int(g in H), int(g in outputs["free"]),
                           int(g in outputs["keep_ranked_hits"]), int(g in S[MUSCLE]), int(g in S[SMOOTH])])
    check(ranked[58] == ranked[152], "identical primary baseline")
    check(protected_panels[82] == protected_panels[152] ==
          (free_panels[58] - {NEURAL}) | {"R-HSA-9675108"}, "protected replacement")
    write(out / "family_comparison.csv",
          "terms BH_column universe ranked_hits rule max_hits gained_vs_ranked lost_vs_ranked optimal_ID_sets cap offset twice_bound ranked_ids", stats)
    write(out / "all_ten_row_maxima.csv", "terms rule hits ids lost_vs_ranked gained_vs_ranked", winners)
    write(out / "family_gene_ledger.csv", "terms symbol ranked maximum protected_maximum muscle smooth_muscle", ledger)
    print("PASS  58, 82, 152 terms. Exact ten-row maxima 912, 954, 956. Retain ranked hits 912, 932, 932.")
    print("PASS  Both 152-term maxima lose the same 22 ranked hits. All 22 occur in Muscle contraction.")


def baselines(out, data, S, rank, q, W):
    B = rank[:10]
    H = union(S, B)
    large = sorted(S, key=lambda i: (-len(S[i]), i))[:10]
    topK = sorted(S, key=lambda i: (-int(data[i]["K"]), i))[:10]
    check(set(topK) == set(large), "size vs hit count")
    check(set(large) - W == {"R-HSA-388396", "R-HSA-76002"}, "size exclusions")
    check(S["R-HSA-388396"] < S["R-HSA-372790"] and S["R-HSA-76002"] < S["R-HSA-109582"], "nested sizes")
    check(W - set(large) == {MUSCLE, "R-HSA-1483257"} and union(S, large) <= union(S, W), "size swap")
    check([len(S[i] - union(S, large)) for i in ["R-HSA-1483257", MUSCLE]] == [58, 28], "size gains")
    keep = [i for i in B if not any(S[i] < S[j] for j in B)]
    check(len(keep) == 5 and union(S, keep) == H and set(keep) == W & set(B), "keep")
    check(q["full_bh"][rank[9]] == q["full_bh"][rank[10]], "exact cutoff tie")
    refill = keep.copy()
    for i in rank:
        if len(refill) == 10:
            break
        if S[i] - union(S, refill):
            refill.append(i)
    rows = []
    for label, p, expected in [
        ("full_BH_ID", B, 514),
        ("full_BH_other_tie", rank[:9] + rank[10:11], 436),
        ("covered_BH_ID", sorted(S, key=lambda i: (q["covered_bh"][i], i))[:10], 351),
        ("most_selected_hits", large, 826),
        ("largest_projected_sets", topK, 826),
        ("keep_five_refill_BH_if_new", refill, 886),
        ("greedy", greedy(S, 10), 912),
        ("pin_smooth_ranked", [SMOOTH] + [i for i in rank if i != SMOOTH][:9], 514),
        ("pin_smooth_greedy", greedy(S, 10, [SMOOTH]), 897),
    ]:
        v = union(S, p)
        check(len(v) == expected and len(set(p)) == 10, label)
        vs_best = union(S, W)
        rows.append([label, len(v), len(v - H), len(H - v), len(union(S) - v), " ".join(p), join(H - v),
                     len(vs_best - v), len(v - vs_best), join(v - vs_best), join(vs_best - v)])
    check(len(union(S, refill) - union(S, W)) == 14 and len(union(S, W) - union(S, refill)) == 40, "manual vs greedy")
    write(out / "baselines_extended.csv", "rule hits gained_vs_ranked lost_vs_ranked omitted ids_in_order lost_symbols gained_moving_to_912 lost_moving_to_912 lost_symbols_moving_to_912 gained_symbols_moving_to_912", rows)
    write(out / "shortlist.csv", "id name full_bh covered_bh active_hits",
          [[i, data[i]["name"], data[i]["full_bh"], data[i]["covered_bh"], join(S[i])] for i in sorted(S)])
    print("PASS  Ranked 514. Most hits 826. Retain five and refill by BH with new hits 886. Greedy 912.")


def omissions(out, data, S, B, W, weights):
    H, V = union(S, B), union(S, W)
    missing = union(S) - V
    check(H <= V and len(missing) == 59, "headline")
    cap, offset, upper2, elevens = bound(S, set(), weights, 11, 913)
    check(len(elevens) == 25 and elevens[0][0] == 930 and elevens[-1][0] == 913, "11 rows")
    choose11 = [(p, union(S, p)) for k, p in elevens]
    check(sum(h >= H for p, h in choose11) == 17, "protected elevens")
    check(sum(len(h) == 914 for p, h in choose11) == 8, "eight panels cover 914")
    flags = Counter(("MAGED1" in h, "MYH10" in h) for p, h in choose11)
    check(flags == {(True, False): 1, (False, True): 9, (False, False): 15}, "required pair counts")
    a, b = V | S[JNK], V | S[EPH]
    check(len(a) == 914 and len(b) == 930 and a - b == {"MAGED1", "BCL2L11"} and len(b - a) == 18, "extra row")
    check([set(p) for p, h in choose11 if "MAGED1" in h] == [W | {JNK}] and
          [set(p) for p, h in choose11 if len(h) == 930] == [W | {EPH}], "11 row identities")
    check([i for i in S if "MYH10" in S[i]] == [EPH] and
          [i for i in S if "MAGED1" in S[i]] == [JNK], "sole carriers")
    write(out / "eleven_at_least_913.csv",
          "hits MAGED1 MYH10 lost_vs_ranked gained_vs_ranked lost_vs_912 gained_vs_912 ids",
          [[len(h), int("MAGED1" in h), int("MYH10" in h), len(H - h), len(h - H), join(V - h), join(h - V), join(p)]
           for p, h in choose11])
    paired = []
    for k, target in [(10, 862), (11, 908), (12, 932)]:
        best, safe, m, c = pinned_values(S, [JNK, EPH], H, k)
        chosen = greedy(S, k, [JNK, EPH])
        check(best == target and m == 18, "double pin")
        check(len(union(S, chosen)) == best, "greedy double pin")
        paired.append([k, m, c, best, safe, join(chosen)])
    write(out / "both_required.csv",
          "rows maximal_residual_sets combinations best_hits best_retaining_ranked_hits best_example_ids", paired)
    carrier_ids = [i for i in S if S[i] & missing]
    check(len(carrier_ids) == 11, "carriers")
    free, safe, carriers = {}, {}, []
    for i in sorted(carrier_ids):
        best, guarded, m, c = pinned_values(S, [i], H, 10)
        p = (W - {MUSCLE}) | {i}
        r = (W - {NEURAL}) | {i}
        x, y = union(S, p), union(S, r)
        check(len(p) == len(r) == 10 and len(x) == best and len(y) == guarded and H <= y, "swap check " + i)
        check(len(union(S, greedy(S, 10, [i]))) == best, "greedy pin " + i)
        check(len(union(S, greedy(S, 10, [i, MUSCLE]))) == guarded and
              H <= union(S, greedy(S, 10, [i, MUSCLE])), "greedy protection " + i)
        free[i], safe[i] = best, guarded
        carriers.append([i, data[i]["name"], m, c, join(S[i] & missing), best, join(p), join(V - x), join(x - V),
                         join(H - x), guarded, join(r), join(V - y), join(y - V), join(H - y)])
    write(out / "carrier_swaps.csv",
          "add_id add_name maximal_residual_sets combinations rescued_symbols free_hits free_ids free_lost_vs_912 free_gained_vs_912 free_lost_vs_ranked protected_hits protected_ids protected_lost_vs_912 protected_gained_vs_912 protected_lost_vs_ranked",
          carriers)
    table = []
    for g in sorted(missing):
        candidates = [i for i in carrier_ids if g in S[i]]
        i = min(candidates, key=lambda j: (-free[j], j))
        j = min(candidates, key=lambda t: (-safe[t], t))
        x = union(S, (W - {MUSCLE}) | {i})
        y = union(S, (W - {NEURAL}) | {j})
        check(g in x & y and len(x) == free[i] and len(y) == safe[j] and H <= y, "gene " + g)
        table.append([g, len(candidates), i, data[i]["name"], data[MUSCLE]["name"], len(x), len(V) - len(x),
                      len(V - x), len(x - V), len(H - x), j, data[j]["name"], data[NEURAL]["name"], len(y),
                      len(V) - len(y), len(V - y), len(y - V), len(H - y), sum(g in h for p, h in choose11), join(candidates)])
    check(sum(row[1] == 1 for row in table) == 38, "single carrier count")
    check(Counter(row[6] for row in table) == {6: 18, 14: 8, 20: 16, 22: 6, 23: 8, 26: 3}, "price histogram")
    check(all(row[18] > 0 for row in table), "each omission reachable with 11")
    write(out / "restore_59.csv",
          "symbol carrier_count add_id add_label remove_label best_hits cost_vs_912 lost_vs_912 gained_vs_912 lost_vs_514 protected_add_id protected_add_label protected_remove_label protected_best_hits protected_cost_vs_912 protected_lost_vs_912 protected_gained_vs_912 protected_lost_vs_514 panels_with_gene_of_25 all_eligible_carriers",
          table)
    print("PASS  59 one-gene questions. Best costs 6 to 26. Every protected solution retains all 514.")
    print("PASS  At least 913 hits in 11 slots. 25 panels, 1 MAGED1, 9 MYH10, 0 both. Both require 12 slots.")


def build(out, filename):
    data, hits, families, q = source()
    weight_table = json.loads(filename.read_text(encoding="utf-8"))
    extended(out, data, hits, families, q, weight_table)
    n, S, col, order = next(cases(hits, families, q))
    W = set(greedy(S, 10))
    baselines(out, data, S, order, q, W)
    omissions(out, data, S, order[:10], W, weight_table["58"]["free"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Write new CSVs to a fresh directory instead of comparing.")
    parser.add_argument("--weights", type=Path, default=ROOT / "bounds.json", help="Optional alternate weight file.")
    args = parser.parse_args()
    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=False)
        build(args.out, args.weights)
    else:
        expected = ROOT / "results"
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            build(out, args.weights)
            names = {p.name for p in out.glob("*.csv")}
            check(len(names) == 9 and names <= {p.name for p in expected.glob("*.csv")}, "CSV inventory")
            for name in sorted(names):
                check((out / name).read_bytes() == (expected / name).read_bytes(), "changed " + name)
            print("PASS ", len(names), "reference CSV files reproduced byte for byte.")


if __name__ == "__main__":
    main()
