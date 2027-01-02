"""Independent mixed-integer optimization check of 24 panel distances plus exploratory PBMC predictor sensitivity.
Requires NumPy and SciPy. Evaluates marker prediction error only (no inference on cell-fraction accuracy)."""
import argparse
import gzip
import hashlib
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from robustness import ROOT, need, read, save
from scipy.optimize import Bounds, LinearConstraint, milp, nnls


def check(raw, out):
    spec = read(ROOT / "sources.csv")[1]
    path = raw / spec["filename"]
    need(hashlib.sha256(path.read_bytes()).hexdigest() == spec["sha256"], "Pin mismatch")
    with gzip.open(path, "rt", encoding="utf-8") as f:
        names = f.readline().strip().split("\t")
        m = np.loadtxt(f, dtype=str, delimiter="\t", usecols=(0,))
    with gzip.open(path, "rt", encoding="utf-8") as f:
        X = np.loadtxt(f, delimiter="\t", skiprows=1, usecols=range(1, 128))
    use = ~np.char.startswith(m, "ERCC-")
    g = m[use].tolist()
    X = X[use]
    X *= 1e6 / X.sum(0)
    need(X.shape == (58219, 127) and len(names) == 127, "Matrix shape")

    def sample(name):
        return X[:, names.index(name)]

    donors = ["925L", "DZQV", "G4YW", "9JD4"]

    def ref(d, types):
        return np.column_stack([np.mean([sample(h + "_" + s) for h in donors if h != d], axis=0) for s in types])

    types = sorted(
        set.intersection(
            *[{name.split("_", 1)[1] for name in names if name.startswith(d + "_") and not name.endswith("_PBMC")} for d in donors]
        )
    )
    need(len(types) == 28, "Common types")
    target = g.index("ENSG00000153563.15")
    mask = np.array([k.split(".")[0] not in ("ENSG00000153563", "ENSG00000172116") for k in g])
    rows = []
    for item in read(out / "pbmc_context.csv"):
        name = item["sample"]
        donor = name.split("_")[0]
        M = ref(donor, types)
        y = sample(name)

        def fit(floor):
            scale = 1 if floor == 0 else np.maximum(floor, M.max(1))[:, None]
            a = (M / scale)[mask]
            b = ((y[:, None] / scale)[mask]).ravel()
            w = nnls(a, b)[0]
            # Check optimality of the unconstrained-sum nonnegative fit before renormalization.
            gradient = a.T @ (a @ w - b)
            tol = 1e-7 * max(1, np.max(np.abs(a.T @ b)))
            need(w.sum() > 0 and gradient.min() >= -tol and np.max(np.abs(w * gradient)) <= tol, "Invalid NNLS solution")
            return float(M[target] @ (w / w.sum()))

        pred = {"uniform": M[target].mean(), "unweighted": fit(0)}
        for j in [1, 10, 100]:
            pred["floor_" + str(j)] = fit(j)
        need(np.isclose(pred["uniform"], float(item["uniform"]), atol=1e-6, rtol=1e-8), "Uniform discrepancy")
        need(np.isclose(pred["unweighted"], float(item["nnls"]), atol=1e-6, rtol=1e-8), "NNLS discrepancy")
        for k, v in pred.items():
            rows.append(dict(sample=name, setting=k, endogenous_tpm=y[target], predicted=v, abs_error=abs(y[target] - v)))
    save(out / "pbmc_sensitivity.csv", rows)
    for key in pred:
        vals = [r["abs_error"] for r in rows if r["setting"] == key]
        print(key, "median absolute error", np.median(vals))

    panel = read(ROOT / "results" / "panel.csv")
    # Optimize over three weights and one binary deletion per gene. Bounds based on extrema
    # over nonnegative weights summing to one. No change to the training reference or observed rows.
    records = read(out / "panel_distance.csv")
    need(len(records) == 24, "Panel cases")
    for item in records:
        d = item["donor"]
        genes = [r["gene"] for r in panel if r["donor"] == d]
        order = [g.index(k) for k in genes]

        def tbl(h):
            return np.column_stack([sample(h + "_" + s)[order] for s in ("CD8_naive", "CD4_naive", "NK")])

        f = float(item["cd8_pct"]) / 100
        q = float(item["nk_pct"]) / 100
        y = tbl(d) @ np.array([f, 1 - f - q, q])
        train = np.stack([tbl(h) for h in donors if h != d])
        lo = np.maximum(0, train.min(0) - 0.25 * train.max(0))
        hi = np.minimum(1e6, 1.25 * train.max(0))
        c = np.r_[np.zeros(3), np.ones(24)]
        scale = np.maximum(1, hi.max(1) + y)
        lows = np.c_[lo, -np.diag(np.maximum(0, lo.max(1) - y))] / scale[:, None]
        highs = np.c_[hi, np.diag(np.maximum(0, y - hi.min(1)))] / scale[:, None]
        A = np.vstack([lows, -highs])
        limit = np.r_[y / scale, -y / scale]
        sol = milp(
            c,
            integrality=c,
            bounds=Bounds(0, 1),
            constraints=[LinearConstraint(A, -np.inf, limit), LinearConstraint(1 - c, 1, 1)],
            options={"mip_rel_gap": 0},
        )
        need(sol.success and np.isclose(sol.fun, int(item["min_genes_excluded"])), "Optimization disagreement")
        u = float(Q(item["feasible_cd8_after"]))
        v = float(Q(item["feasible_nk_after"]))
        reject = set(item["one_exclusion_set"].split("|"))
        Z = np.r_[u, 1 - u - v, v, [int(h in reject) for h in genes]]
        need(max(A @ Z - limit) < 1e-7 and min(Z) > -1e-7 and np.isclose(c @ Z, sol.fun), "Invalid feasible point")
    print("24/24 minimum gene exclusions confirmed by independent mixed integer optimization")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--raw", type=Path, required=True)
    p.add_argument("--out", type=Path, default=Path("new_checks"))
    args = p.parse_args()
    check(args.raw, args.out)
