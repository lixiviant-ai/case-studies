"""Optional independent SciPy (scipy.optimize.milp) baseline. Never submits requests."""
import csv
import json
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix, eye, hstack
from check_ten import check

ROOT = Path(__file__).resolve().parent


def solve(file, slots=None, exclude=(), pin=None, block=()):
    req = json.loads((ROOT / "examples" / file).read_text(encoding="utf-8"))
    genes = req["active_genes"]
    members = {t["id"]: set(t["genes"]) for t in req["terms"]}
    labels = list(members)
    n, m = len(genes), len(labels)
    # A x >= y ensures a credited gene appears in at least one selected term.
    A = csc_matrix([[int(g in members[t]) for t in labels] for g in genes])
    c = [LinearConstraint(hstack([A, -eye(n)]), 0, np.inf)]
    size, hits = np.r_[np.ones(m), np.zeros(n)], np.r_[np.zeros(m), np.ones(n)]
    target = n - req["unexplained_gene_slack"]
    if slots is None:
        c.append(LinearConstraint(hits, target, np.inf))
        objective = size
    else:
        c.append(LinearConstraint(size, 0, slots))
        objective = -hits
    if exclude:
        c.append(LinearConstraint(np.r_[[int(i in exclude) for i in labels], np.zeros(n)], 0, len(exclude) - 1))
    for panel in block:
        c.append(LinearConstraint(np.r_[[int(i in panel) for i in labels], np.zeros(n)], 0, len(panel) - 1))
    if pin:
        c.append(LinearConstraint(np.r_[[int(i == pin) for i in labels], np.zeros(n)], 1, 1))
    r = milp(objective, integrality=1, bounds=Bounds(0, 1), constraints=c, options={"mip_rel_gap": 0.0})
    check(r.success and r.status == 0 and abs(r.mip_gap) < 1e-10, "unresolved MILP " + file)
    check(np.max(np.abs(np.rint(r.x) - r.x)) < 1e-6, "noninteger incumbent")
    chosen = {i for i, x in zip(labels, r.x[:m]) if x > 0.5}
    covered = set().union(*(members[t] for t in chosen))
    check((not pin or pin in chosen) and (not exclude or not set(exclude) <= chosen), "panel constraints")
    if slots is None:
        check(len(covered) >= target and abs(len(chosen) - r.fun) < 1e-6, "minimum cost")
    else:
        check(len(chosen) <= slots and abs(len(covered) + r.fun) < 1e-6, "maximum coverage")
    return chosen, len(covered)


def table(file):
    with (ROOT / "results" / file).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


if __name__ == "__main__":
    print("SciPy", scipy.__version__, "NumPy", np.__version__)
    f = "cover_58.json"
    W = {r["id"] for r in table("panels.csv") if r["method"] == "coverage"}
    for k in [9, 10, 11]:
        chosen, h = solve(f, k)
        check(h == {9: 884, 10: 912, 11: 930}[k] and (k != 10 or chosen == W), "frontier")
        print(k, "slots:", h, "hits")
    second, h = solve(f, 10, exclude=W)
    check(h == 906 and second == W - {"R-HSA-397014"} | {"R-HSA-2682334"}, "runner-up")
    print("Excluding the winning set:", h)
    for r in table("pins.csv"):
        chosen, h = solve(f, 10, pin=r["id"])
        check(h == int(r["best"]), r["name"])
        print("Pinned", r["name"], h)
    for r in table("request_targets.csv"):
        chosen, h = solve(r["file"])
        check(len(chosen) == int(r["local_min_size"]), r["file"])
        print(r["file"], "minimum labels", len(chosen), "covered hits", h)
    print("14 local MILP checks passed. Checking the 11-label alternatives now.")
    panels = []
    for _ in range(26):
        chosen, h = solve("cover_58_slack_58.json", block=panels)
        if len(chosen) > 11:
            break
        check(len(chosen) == 11 and chosen not in panels, "repeated or shorter solution")
        panels.append(chosen)
    check(len(chosen) > 11 and len(panels) == 25, "no more 11-label optima")
    check({frozenset(p) for p in panels} == {frozenset(r["ids"].split()) for r in table("slack58_panels.csv")}, "panel IDs")
    print("Found precisely the same 25 eleven-label sets at slack 58 by repeated exclusions.")
