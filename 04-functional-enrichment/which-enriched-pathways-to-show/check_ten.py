"""Check the 339-mark integer upper bound using integer arithmetic, independently of any optimizer."""
import csv
import json
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def check(ok, message):
    if not ok:
        raise ValueError(message)


def verify_marks(sets, marks):
    w = marks["weights"]
    check(len(sets) == 58 and len(w) == 971 and set(w) == set().union(*sets.values()), "universe")
    check(type(marks["denominator"]) is int and marks["denominator"] == 1, "scale")
    check(all(type(v) is int and v in (0, 1) for v in w.values()) and sum(w.values()) == 339, "marks")
    count = {i: sum(w[g] for g in genes) for i, genes in sets.items()}
    check(max(count.values()) == marks["integer_cap"] == 28, "cap")
    winners = {i for i in count if count[i] == 28}
    check(len(winners) == len(marks["optimal_panel"]) == 10 and winners == set(marks["optimal_panel"]), "unique panel")

    def union(ids):
        return set().union(*(sets[i] for i in ids))

    check(len(union(winners)) == 971 - 339 + 10 * 28 == 912, "attainment")
    # Fewer than ten gives at most 884. To score at least 906, a runner-up
    # must have total deficit <= 6, with deficit = 28 minus a term's mark count.
    eligible = sorted(i for i in count if count[i] >= 22)
    checks = []
    for ids in combinations(eligible, 10):
        if set(ids) == winners or sum(28 - count[i] for i in ids) > 6:
            continue
        checks.append((len(union(ids)), ids))
    checks.sort(reverse=True)
    check(len(checks) == 85 and checks[0][0] == 906 > checks[1][0], "second place")
    other = set(checks[0][1])
    check(winners - other == {"R-HSA-397014"} and other - winners == {"R-HSA-2682334"}, "replacement")
    check(len(union(winners) - union(other)) == 24 and len(union(other) - union(winners)) == 18, "trade")
    return count, checks


if __name__ == "__main__":
    with (ROOT / "results" / "shortlist.csv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    check(len(rows) == 58, "number of rows")
    S = {r["id"]: set(r["active_hits"].split()) for r in rows}
    verify_marks(S, json.loads((ROOT / "input" / "ten_marks.json").read_text(encoding="utf-8")))
    print("Unique ten: 912 of 971. Unique runner-up: 906. Checked the mark cap and 85 possible challengers at 906 or higher.")
