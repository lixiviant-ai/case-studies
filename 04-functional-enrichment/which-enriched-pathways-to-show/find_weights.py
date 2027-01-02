"""Optional weight discovery for audit_display.py using scipy.optimize.linprog."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import linprog
from audit_display import source, cases, union, check, bound


def search(S, must, target):
    genes = sorted(union(S))
    A = np.array([[int(g in row) for g in genes] for row in S.values()])
    result = linprog(np.r_[-np.ones(len(genes)), 10],
                     A_ub=np.c_[A, -np.ones(len(A))], b_ub=np.zeros(len(A)),
                     bounds=[(0, None if g in must else 1) for g in genes] + [(0, None)])
    check(result.success, "linear optimization failed")
    weights = {g: int(round(2 * v)) for g, v in zip(genes, result.x) if round(2 * v)}
    # A different optimizer can suggest different marks. Reject weak or invalid guesses.
    cap, offset, upper2, panels = bound(S, must, weights, 10, target)
    check(upper2 // 2 == target and panels, "candidate failed exact check")
    print("Terms", len(S), "protected", len(must), "bound x2", upper2, "panels", len(panels))
    return weights


if __name__ == "__main__":
    check(len(sys.argv) == 2, "Provide a new output filename")
    dest = Path(sys.argv[1])
    check(not dest.exists(), "refusing to overwrite")
    data, hits, families, q = source()
    weights_out = {}
    for n, S, col, rank in cases(hits, families, q):
        weights_out[str(n)] = {
            "free": search(S, set(), {58: 912, 82: 954, 152: 956}[n]),
            "keep_ranked_hits": search(S, union(S, rank[:10]), {58: 912, 82: 932, 152: 932}[n]),
        }
    with dest.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(weights_out, f, sort_keys=True, indent=1)
        f.write("\n")
