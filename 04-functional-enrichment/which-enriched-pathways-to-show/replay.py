"""Offline, deterministic rebuild from pinned inputs. Python 3.10+ standard library."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import comb, isclose
from pathlib import Path
from tempfile import TemporaryDirectory
from check_ten import check, verify_marks

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "input"
COMPANION_EXTRA_TABLES = {
    "explain_pathways_local_summary.csv",
    "explain_pathways_decoded_panels.csv",
    "all_ten_row_maxima.csv",
    "baselines_extended.csv",
    "both_required.csv",
    "carrier_swaps.csv",
    "eleven_at_least_913.csv",
    "family_comparison.csv",
    "family_gene_ledger.csv",
    "restore_59.csv",
}


def read(file):
    with (SRC / file).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if file.endswith(".tsv") else ","))


def indexed(file):
    data = read(file)
    result = {r["id"]: r for r in data}
    check(len(data) == len(result), "duplicate IDs in " + file)
    return result


def write(path, headers, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(headers.split())
        w.writerows(rows)


def joined(values):
    return " ".join(sorted(values))


def U(sets, ids=None):
    return set().union(*(sets[i] for i in (sets if ids is None else ids)))


@lru_cache(None)
def tail(N, n, K, k):
    # Draw K from N including n selected symbols. Hypergeometric symmetry.
    a = comb(n, k) * comb(N - n, K - k)
    total = a
    for j in range(k, min(n, K)):
        a = a * (n - j) * (K - j) // ((j + 1) * (N - n - K + j + 1))
        total += a
    return Fraction(total, comb(N, K))


def adjust(p):
    order = sorted(p, key=lambda i: (p[i], i))
    q = {}
    running = Fraction(1)
    for j in range(len(order), 0, -1):
        i = order[j - 1]
        running = min(running, len(p) * p[i] / j)
        q[i] = running
    return q


def source():
    for r in csv.DictReader((ROOT / "sources.csv").read_text(encoding="utf-8").splitlines()):
        check(hashlib.sha256((SRC / r["file"]).read_bytes()).hexdigest() == r["sha256"], r["file"])
    b = json.loads((SRC / "batch_full.json").read_text(encoding="utf-8"))
    rows = indexed("paired_terms.csv")
    ledger = indexed("decision_ledger.csv")
    short = indexed("shortlist_58.csv")
    check(b["taxon_id"] == 9606 and len(b["contrasts"]) == 1 and b["multiplicity"] == "BH", "study")
    active = set(b["contrasts"][0])
    universe = set(b["universe"])
    check(len(active) == len(b["contrasts"][0]) == 3811 and len(universe) == len(b["universe"]) == 14001 and active <= universe, "background")
    terms = {r["id"]: set(r["genes"]) for r in b["terms"]}
    check(len(terms) == len(b["terms"]) == 1564 and terms.keys() == rows.keys() == ledger.keys(), "term family")
    check(all(len(terms[t["id"]]) == len(t["genes"]) for t in b["terms"]), "duplicate gene")
    covered = U(terms)
    check(covered <= universe and len(covered & active) == 2285 and len(covered) == 7642, "projected sets")
    hits = {i: t & active for i, t in terms.items()}
    for i, r in rows.items():
        check(len(hits[i]) == int(r["k"]) and len(terms[i]) == int(r["K"]) and 10 <= len(terms[i]) <= 500, "membership " + i)
        check(r["name"] == ledger[i]["name"], "name " + i)
    passing = {}
    for label, N, n in [("covered", 7642, 2285), ("full", 14001, 3811)]:
        p = {i: tail(N, n, len(terms[i]), len(hits[i])) for i in terms}
        q = adjust(p)
        for i in terms:
            for field, val in [("p", p[i]), ("bh", q[i])]:
                check(isclose(float(val), float(rows[i][label + "_" + field]), rel_tol=2e-11, abs_tol=0), "prior p/BH " + i)
        passing[label] = {i for i in q if q[i] <= Fraction(1, 20)}
    strata = read("strata_terms.csv")
    check(len(strata) == 3128 and {(r["background"], r["id"]) for r in strata} == set(product(["strict", "strict_covered"], terms)), "strata")
    strict = set(terms)
    for r in strata:
        for j in ["1", "2", "4", "8"]:
            flag = Decimal(r["bh_" + j]) <= Decimal("0.05")
            check(flag == bool(int(r["reject_" + j])), "stratified decision")
            if not flag:
                strict.discard(r["id"])
    all128 = {i for i, r in rows.items() if int(r["full_passing_patterns"]) == int(r["covered_passing_patterns"]) == 64}
    check(set(short) == all128 & strict == {i for i in ledger if ledger[i]["all_136"] == "1"} and len(short) == 58, "intersection")
    check(all(r == ledger[i] for i, r in short.items()), "shortlist and ledger")
    check(set(short) <= passing["covered"] <= passing["full"] and len(passing["covered"]) == 82 and len(passing["full"]) == 152, "threshold sets")
    ordered = sorted(short, key=lambda i: (q[i], i))
    check(ordered == sorted(short, key=lambda i: (Decimal(rows[i]["full_bh"]), i)), "saved rank")
    a, b = ordered[9:11]
    check(q[ordered[8]] < q[a] == q[b] < q[ordered[11]] and p[a] < p[b], "genuine BH tie")
    return rows, terms, active, {58: set(short), 82: passing["covered"], 152: passing["full"]}


def greedy(sets, k=None, pins=()):
    order = list(pins)
    unseen = U(sets) - U(sets, order)
    while unseen and (k is None or len(order) < k):
        i = min(sets, key=lambda i: (-len(sets[i] & unseen), i))
        order.append(i)
        unseen -= sets[i]
    return order


def all_minima(sets, drop=None):
    # Each gene needs one term from its support. Superset constraints are redundant.
    support = defaultdict(set)
    for i, members in sets.items():
        for g in members:
            if g != drop:
                support[g].add(i)
    minimal = []
    for c in sorted(set(map(frozenset, support.values())), key=lambda a: (len(a), sorted(a))):
        if not any(d <= c for d in minimal):
            minimal.append(c)
    mandatory = frozenset(next(iter(c)) for c in minimal if len(c) == 1)
    winners = set()
    best = len(sets) + 1

    def visit(p):
        nonlocal best
        if len(p) > best:
            return
        c = next((s for s in minimal if s.isdisjoint(p)), None)
        if c is None:
            if len(p) < best:
                best = len(p)
                winners.clear()
            winners.add(p)
        elif len(p) < best:
            for i in sorted(c):
                visit(p | {i})

    visit(mandatory)
    check(winners and all(set(support) <= U(sets, p) for p in winners), "cover")
    return winners


def maximal_masks(sets):
    # Replacing a subset by a superset preserves or increases coverage.
    # Valid only for VALUES with unit costs and optional unused slots.
    ids = {frozenset(sets[i]): i for i in sorted(sets, reverse=True)}
    bits = {g: 1 << j for j, g in enumerate(sorted(U(sets)))}
    return {i: sum(bits[g] for g in t) for t, i in ids.items() if t and not any(t < u for u in ids)}


def frontier(sets):
    masks = list(maximal_masks(sets).values())
    check(len(masks) == 20, "maximal sets")
    scores = [0] * (len(masks) + 1)

    def scan(j, k, value):
        if j == len(masks):
            scores[k] = max(scores[k], value.bit_count())
            return
        scan(j + 1, k, value)
        scan(j + 1, k + 1, value | masks[j])

    scan(0, 0, 0)
    return scores


def constrained(sets, pin):
    rest = {i: v - sets[pin] for i, v in sets.items()}
    masks = maximal_masks(rest)

    def count(ids):
        mask = 0
        for i in ids:
            mask |= masks[i]
        return mask.bit_count() + len(sets[pin])

    return max(count(p) for p in combinations(sorted(masks), 9))


def sensitivity(out, terms, active, sets, winner):
    # Eligibility is frozen. Only symbol membership is varied.
    choices = [(r["choice_0"], r["choice_1"]) for r in read("choices.csv")]
    fixed = active - set().union(*map(set, choices))
    check(len(fixed) == 3805 and len(choices) == 6 and len(set().union(*map(set, choices))) == 12, "hub choices")
    universe = U(terms)
    base, selected = U(sets), U(sets, winner)
    missing = base - selected
    records, patterns = [], set()

    def record(name, panel, n_settings):
        alt = {i: terms[i] & panel for i in sets}
        genes, covered = U(alt), U(alt, winner)
        removed, added = base - genes, genes - base
        check(removed <= {"RUNX1", "PLCB1", "PLCG2", "CACNA1C"} and added <= {"MCL1"}, "membership changes")
        bound = 906 + len(added)
        check(genes - covered == missing and len(covered) > bound, "same unique winner and omissions")
        patterns.add(frozenset(genes))
        records.append([
            name, n_settings, len(genes), len(covered), bound, len(missing),
            joined(removed), joined(added), int(set(greedy(alt, 10)) == set(winner)),
        ])

    ps = read("patterns.csv")
    check(len(ps) == 64 and {r["pattern"] for r in ps} == {"m" + format(j, "06b") for j in range(64)}, "patterns")
    for r in ps:
        name = r["pattern"]
        panel = fixed | {pair[int(bit)] for pair, bit in zip(choices, name[1:])}
        check(len(panel) == int(r["selected_full"]) and len(panel & universe) == int(r["selected_covered"]), name)
        if name == "m000111":
            check(panel == active, "reference")
        record(name, panel, 2)
    strict = {r["entity_id"] for r in read("bands.tsv")}
    check(len(strict) == 13837 and len(strict & active) == 3790 and len(strict & active & universe) == 2281, "one to one")
    for r in read("strata_terms.csv"):
        t = terms[r["id"]] & strict
        check(len(t) == int(r["K"]) and len(t & active) == int(r["k"]), "strict membership")
    record("one_to_one", active & strict, 8)
    check(len(patterns) == 32 and sum(r[1] for r in records) == 136, "distinct unions")
    write(out / "sensitivity.csv", "pattern settings union winner_covered other_panel_upper_bound missed removed added greedy_same_ids", records)


def complete(out, rows, terms, active, families):
    stats, members, panels, requests = [], [], [], []
    for n, eligible in families.items():
        sets = {i: terms[i] & active for i in sorted(eligible)}
        genes = U(sets)
        opt = all_minima(sets)
        k = len(next(iter(opt)))
        shared, used = set.intersection(*map(set, opt)), set.union(*map(set, opt))
        distinct = {frozenset(v): i for i, v in reversed(list(sets.items()))}
        alt = all_minima({i: s for s, i in distinct.items()})
        vals = (len(genes), k, len(opt), len(shared), len(used - shared), n - len(used), len(distinct), len(alt))
        check(vals == {58: (971, 19, 2, 18, 2, 38, 56, 1), 82: (1029, 21, 6, 19, 5, 58, 77, 3), 152: (1264, 38, 24, 34, 9, 109, 142, 12)}[n], "all optima")
        check(len(greedy(sets)) == k, "greedy full")
        stats.append([n, *vals])
        for i in sets:
            members.append([
                n, i, rows[i]["name"], len(sets[i]), sum(i in p for p in opt),
                "all" if i in shared else "some" if i in used else "none",
            ])
        for p in sorted(opt, key=joined):
            panels.append([n, 0, k, joined(p), ""])
        if n == 58:
            twins = {"R-HSA-9658195", "R-HSA-9824443"}
            check(used - shared == twins and len({frozenset(sets[i]) for i in twins}) == 1 and len(sets[min(twins)]) == 57, "infection labels")
            exclusive = genes - U(sets, set(sets) - twins)
            check(exclusive == set("CD163 DVL2 ENTPD1 FCGR2A GGT5 MYO1C NT5E PLK2".split()), "exclusive hits")
            write(out / "pair_only.csv", "symbol", [[g] for g in sorted(exclusive)])
            pool = set()
            for g in sorted(genes):
                pool.update(all_minima(sets, g))
            size = min(map(len, pool))
            relaxed = [p for p in pool if len(p) == size]
            check(size == 18 and len(relaxed) == 2 and all(genes - U(sets, p) == {"MAGED1"} for p in relaxed), "slack one")
            check([i for i in sets if "MAGED1" in sets[i]] == ["R-HSA-193648"], "MAGED1")
            for p in sorted(relaxed, key=joined):
                panels.append([n, 1, size, joined(p), "MAGED1"])
        for slack, cost in ([(0, k), (1, 18), (59, 10), (58, 11)] if n == 58 else [(0, k)]):
            name = f"cover_{n}" + (f"_slack_{slack}" if slack else "") + ".json"
            file = ROOT / "examples" / name
            req = json.loads(file.read_text(encoding="utf-8"))
            check(req == {
                "schema": "lixiviant.functional.explain-pathways.request.v1",
                "terms": [{"genes": sorted(sets[i]), "id": i} for i in sets],
                "active_genes": sorted(genes),
                "alternatives": 16,
                "unexplained_gene_slack": slack,
            }, name)
            requests.append([
                name, hashlib.sha256(file.read_bytes()).hexdigest(), n, len(genes),
                sum(map(len, sets.values())), slack, len(genes) - slack, cost, "local_reference_only",
            ])
    write(out / "full_cover_counts.csv", "terms hits size optima always sometimes never distinct_hit_sets optima_after_dedup", stats)
    write(out / "full_cover_terms.csv", "terms id name hits times_used membership", members)
    write(out / "minimum_covers.csv", "terms slack size panel omitted", panels)
    write(out / "request_targets.csv", "file sha256 terms genes memberships slack target local_min_size evidence", requests)


def eleven(out, S, marks):
    # To reach 913 in 11 rows, the total of 28-minus-marked deficits
    # must be <= 632+11*28-913 = 27. Every rejected branch violates it.
    deficit = {i: 28 - marks[i] for i in S}
    ids = sorted(S, key=lambda i: (deficit[i], i))
    valid = []
    tested = 0

    def visit(start, selected, room):
        nonlocal tested
        left = 11 - len(selected)
        if left == 0:
            tested += 1
            score = len(U(S, selected))
            if score >= 913:
                valid.append((score, frozenset(selected)))
            return
        for pos in range(start, len(ids) - left + 1):
            i = ids[pos]
            if left * deficit[i] > room:
                break
            visit(pos + 1, selected + [i], room - deficit[i])

    visit(0, [], 27)
    check(tested == 20856 and len(valid) == 25, "slack 58 panels")
    valid.sort(key=lambda p: (-p[0], joined(p[1])))
    core = set.intersection(*(set(p) for _, p in valid))
    used = set.union(*(set(p) for _, p in valid))
    check(len(core) == 8 and len(used) == 25 and valid[0][0] == 930 and valid[-1][0] == 913, "slack 58 scope")
    check(sum(k == 930 for k, p in valid) == 1 and sum(k == 913 for k, p in valid) == 2, "endpoints")
    write(out / "slack58_panels.csv", "covered missed ids", [[v, 971 - v, joined(p)] for v, p in valid])
    write(
        out / "slack58_terms.csv",
        "id times_used membership",
        [[i, sum(i in p for _, p in valid), "all" if i in core else "some" if i in used else "none"] for i in sorted(S)],
    )


def build(out):
    rows, terms, active, families = source()
    S = {i: terms[i] & active for i in sorted(families[58])}
    genes = U(S)
    write(
        out / "shortlist.csv",
        "id name full_bh covered_bh active_hits",
        [[i, rows[i]["name"], rows[i]["full_bh"], rows[i]["covered_bh"], joined(S[i])] for i in S],
    )
    marks = json.loads((SRC / "ten_marks.json").read_text(encoding="utf-8"))
    counts, rivals = verify_marks(S, marks)
    write(out / "mark_counts.csv", "id name marked deficit", [[i, rows[i]["name"], counts[i], 28 - counts[i]] for i in S])
    write(out / "challengers.csv", "coverage ids", [[score, joined(p)] for score, p in rivals])
    ranking = sorted(S, key=lambda i: (Decimal(rows[i]["full_bh"]), i))
    order = greedy(S)
    T, W = ranking[:10], order[:10]
    check(W == marks["optimal_panel"] and len(order) == 19, "greedy optimal panel")
    shared = set(T) & set(W)
    check(len(shared) == 5 and U(S, shared) == U(S, T) <= U(S, W), "all ranked hits retained")
    check(len(U(S, T)) == 514 and len(U(S, ranking[:9] + ranking[10:11])) == 436, "cutoff tie")
    other = sorted(S, key=lambda i: (Decimal(rows[i]["covered_bh"]), i))[:10]
    check(len(U(S, other)) == 351, "covered BH order")
    write(
        out / "baselines.csv",
        "method coverage ids_in_order",
        [
            [label, len(U(S, p)), " ".join(p)]
            for label, p in [
                ("full_BH_ID", T),
                ("full_BH_other_tie", ranking[:9] + ranking[10:11]),
                ("covered_BH_ID", other),
                ("full_BH_include_tie", ranking[:11]),
                ("coverage", W),
                ("runner_up", rivals[0][1]),
            ]
        ],
    )
    ledger = []
    for g in sorted(genes):
        a, b = [joined(i for i in p if g in S[i]) for p in (T, W)]
        ledger.append([
            g, int(bool(a)), int(bool(b)), a, b, marks["weights"][g],
            joined(i for i in S if g in S[i]), int(g in U(S, rivals[0][1])),
        ])
    write(out / "genes.csv", "symbol ranked coverage ranked_ids coverage_ids marked all_ids runner_up", ledger)
    write(out / "omitted_59.csv", "symbol eligible_ids", [[r[0], r[6]] for r in ledger if not r[2]])
    write(out / "new_398.csv", "symbol coverage_ids", [[r[0], r[4]] for r in ledger if not r[1] and r[2]])
    swaps = []
    for i in T:
        if i in shared:
            continue
        parent = [j for j in sorted(shared) if S[i] <= S[j]]
        check(len(parent) == 1, "subset example")
        j = parent[0]
        swaps.append([i, rows[i]["name"], len(S[i]), j, rows[j]["name"]])
    write(out / "subsets.csv", "removed_id removed_name hits retained_id retained_name", swaps)
    retained = [i for i in T if i in shared]
    panels = []
    for label, p in [("ranked", T), ("coverage", W), ("keep_then_add", retained + [j for j in W if j not in shared])]:
        seen = set()
        for j, i in enumerate(p, 1):
            new = S[i] - seen
            seen |= S[i]
            panels.append([
                label, j, i, rows[i]["name"], rows[i]["full_bh"], len(S[i]), len(new), len(seen),
                len(S[i] - U(S, set(p) - {i})), int(i in shared),
            ])
    write(out / "panels.csv", "method step id name full_bh hits new_hits total private shared_label", panels)
    best = frontier(S)
    check(best[9:12] == [884, 912, 930] and best[18:20] == [970, 971], "frontier")
    curve = []
    for k in range(1, 20):
        a, b = len(U(S, ranking[:k])), len(U(S, order[:k]))
        check(b == best[k], "frontier " + str(k))
        curve.append([k, a, b, best[k], b - a, ranking[k - 1], order[k - 1]])
    write(out / "frontier.csv", "slots ranked greedy optimum difference ranked_added greedy_added", curve)
    pinned = []
    for pin, pred in [("R-HSA-445355", 897), ("R-HSA-1474290", 884), ("R-HSA-193648", 886), ("R-HSA-2682334", 906)]:
        p = greedy(S, 10, [pin])
        v = U(S, p)
        check(len(v) == constrained(S, pin) == pred, "pinned " + pin)
        pinned.append([
            pin, rows[pin]["name"], len(v), 912 - len(v), len(U(S, W) - v), len(v - U(S, W)),
            joined(set(W) - set(p)), joined(set(p) - set(W)), joined(p),
        ])
    write(out / "pins.csv", "id name best net_loss lost gained removed added example_panel", pinned)
    eleven(out, S, counts)
    sensitivity(out, terms, active, S, W)
    complete(out, rows, terms, active, families)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="write tables to a new directory instead of comparing")
    args = parser.parse_args()
    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=False)
        build(args.out)
    else:
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            build(out)
            files = list(out.glob("*.csv"))
            rebuilt_names = {f.name for f in files}
            actual_names = {f.name for f in (ROOT / "results").glob("*.csv")}
            check(
                rebuilt_names <= actual_names and (actual_names - rebuilt_names) <= COMPANION_EXTRA_TABLES,
                "results list",
            )
            for f in files:
                check(f.read_bytes() == (ROOT / "results" / f.name).read_bytes(), "changed " + f.name)
            print("Verified", len(files), "rebuilt tables and six local request inputs.")
    print("BH 514, coverage 912, omitted 59, runner-up 906. No service call.")
