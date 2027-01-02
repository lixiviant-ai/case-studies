"""Optional independent cross-check of every new maximum using unreduced hits."""
import numpy as np
import scipy
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import csc_matrix, hstack, eye
from audit_display import source, cases, union, check, read, ROOT

RESULTS = ROOT / "results"


def make_optimizer(S):
    ids, genes = sorted(S), sorted(union(S))
    n, m = len(ids), len(genes)
    A = csc_matrix([[int(g in S[i]) for i in ids] for g in genes])
    incidence = LinearConstraint(hstack([A, -eye(m)]), 0, np.inf)
    rowcount = np.r_[np.ones(n), np.zeros(m)]
    objective = np.r_[np.zeros(n), -np.ones(m)]

    def verify_case(slots, required, expected):
        # Fix covered-gene variables directly, so that a required gene
        # with many possible carriers does not force a particular term.
        lower = np.r_[np.zeros(n), [int(g in required) for g in genes]]
        res = milp(objective, integrality=1, bounds=Bounds(lower, 1),
                   constraints=[incidence, LinearConstraint(rowcount, 0, slots)],
                   options={"mip_rel_gap": 0.0})
        check(res.success, res.message)
        panel = [i for v, i in zip(res.x, ids) if v > 0.5]
        actual = union(S, panel)
        check(len(panel) <= slots and required <= actual, "infeasible")
        check(len(actual) == int(expected) and abs(res.fun + len(actual)) < 1e-6,
              "objective mismatch " + str(expected))
    return verify_case


if __name__ == "__main__":
    print("SciPy", scipy.__version__, "NumPy", np.__version__)
    data, hits, families, q = source()
    for n, S, col, rank in cases(hits, families, q):
        verify_case = make_optimizer(S)
        H = union(S, rank[:10])
        for row in read(RESULTS / "family_comparison.csv"):
            if int(row["terms"]) == n:
                verify_case(10, set() if row["rule"] == "free" else H, row["max_hits"])
        print("PASS ", n, "free and protected maximum")
        if n != 58:
            continue
        singles = read(RESULTS / "restore_59.csv")
        check(len(singles) == 59 and len({r["symbol"] for r in singles}) == 59, "single inventory")
        for row in singles:
            required = {row["symbol"]}
            verify_case(10, required, row["best_hits"])
            verify_case(10, H | required, row["protected_best_hits"])
        print("PASS  All 118 single-gene objectives")
        for row in read(RESULTS / "both_required.csv"):
            required = {"MAGED1", "MYH10"}
            verify_case(int(row["rows"]), required, row["best_hits"])
            verify_case(int(row["rows"]), H | required, row["best_retaining_ranked_hits"])
        print("PASS  All six two-gene objectives")
    print("PASS  130 MILP checks of objective values. Exact ties are checked by audit_display.py.")
