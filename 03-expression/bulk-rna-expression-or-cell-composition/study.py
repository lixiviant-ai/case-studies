"""GSE107011 constructed mixtures and separate PBMC checks. Runs locally."""
import argparse
import csv
import gzip
import hashlib
import itertools as it
import urllib.request
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, nnls

ROOT = Path(__file__).resolve().parent
D = ("9JD4", "925L", "G4YW", "DZQV")
T = ("CD8_naive", "CD4_naive", "NK")
TARGET = "ENSG00000153563.15"
TOTAL = 1e6
WIDTHS = (0.0, 0.10, 0.25)


def need(test, msg):
    if not test:
        raise ValueError(msg)


def table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sources(folder, fetch):
    folder.mkdir(parents=True, exist_ok=True)
    with (ROOT / "sources.csv").open(encoding="utf-8") as f:
        files = list(csv.DictReader(f))
    paths = []
    for spec in files:
        path = folder / spec["filename"]
        if not path.exists() and fetch:
            with urllib.request.urlopen(spec["url"], timeout=90) as resp:
                data = resp.read(30000000)
            need(hashlib.sha256(data).hexdigest() == spec["sha256"], "Source changed. Inspect before updating pins.")
            with path.open("xb") as f:
                f.write(data)
        need(hashlib.sha256(path.read_bytes()).hexdigest() == spec["sha256"], str(path) + " hash mismatch")
        paths.append(path)
    with paths[0].open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
        (hit,) = [r for r in rows if r["ID"] == "CD8A"]
    with (ROOT / "pilot/signature.csv").open(encoding="utf-8") as f:
        (expected,) = list(csv.DictReader(f))
    need(len(rows) == 170 and all(hit["T.cells." + c] == expected[c.lower()] for c in ("CD8", "CD4")), "Signature mismatch")
    return paths[1]


def read(path, out):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        r = csv.reader(f, delimiter="\t")
        names = next(r)[1:]
        ids = []
        a = np.empty((58311, 127))
        for i, row in enumerate(r):
            need(len(row) == 128, "Invalid row width")
            ids.append(row[0])
            a[i] = row[1:]
    need(len(names) == len(set(names)) == 127 and len(ids) == len(set(ids)) == 58311, "Unexpected IDs or dimensions")
    need(np.isfinite(a).all() and a.min() >= 0 and np.abs(a.sum(0) - TOTAL).max() < 1, "Unrecognized scale")
    g = np.array([key.startswith("ENSG") for key in ids])
    need(g.sum() == 58219 and sum(key.startswith("ERCC-") for key in ids) == 92, "Unexpected feature type")
    ids = np.array(ids)[g]
    need([x for x in ids if x.split(".")[0] == "ENSG00000153563"] == [TARGET], "Ambiguous target")
    sums = a[g].sum(0)
    table(
        out / "scale.csv",
        [
            dict(
                sample=n,
                all_tpm=a[:, i].sum(),
                ercc=a[~g, i].sum(),
                endogenous=sums[i],
                multiplier=TOTAL / sums[i],
            )
            for i, n in enumerate(names)
        ],
    )
    x = a[g] / sums * TOTAL
    return ids, dict(zip(names, x.T))


def panel(train, ids):
    # train is training donors x genes x components. A single common panel for both fits.
    keep = np.array([s.split(".")[0] not in ("ENSG00000153563", "ENSG00000172116") for s in ids])
    answer = []
    for j in range(3):
        lo = train[:, :, j].min(0)
        hi = np.delete(train, j, axis=2).max((0, 2))
        score = (lo - hi) / (train[:, :, j].max(0) + 1)
        eligible = np.flatnonzero(keep & (lo >= 10) & (lo > hi))
        group = sorted(eligible, key=lambda i: (-score[i], ids[i]))[:8]
        need(len(group) == 8, "Insufficient eligible markers for " + T[j])
        answer.extend(group)
    need(len(set(answer)) == 24, "Duplicated panel marker")
    return np.array(answer)


def simplex(a, y):
    """All nonempty faces for a simplex of size 2 or 3, including vertices."""
    best = None
    for k in range(1, a.shape[1] + 1):
        for cols in it.combinations(range(a.shape[1]), k):
            base = a[:, cols[0]]
            v = np.linalg.lstsq(a[:, cols[1:]] - base[:, None], y - base, rcond=None)[0] if k > 1 else np.array([])
            weights = np.zeros(a.shape[1])
            weights[list(cols)] = np.r_[1 - v.sum(), v]
            if weights.min() < -1e-10:
                continue
            weights = np.maximum(0, weights)
            weights /= sum(weights)
            error = np.linalg.norm(a @ weights - y)
            if best is None or error < best[0]:
                best = (error, weights)
    return best[1]


def fit(a, y, method):
    if method == "simplex":
        w = simplex(a, y)
    else:
        w = nnls(a, y)[0]
        need(w.sum() > 0, "NNLS zero solution")
        w = w / w.sum()
    return w, np.linalg.norm(a @ w - y) / np.linalg.norm(y)


def implied(y, w, h):
    if w[0] < 1e-9:
        return None
    x = (y - w[1:] @ h[1:]) / w[0]
    return x if 0 <= x <= TOTAL else None


def sign(x, eps=1e-7):
    return "up" if x > eps else ("down" if x < -eps else "flat")


def interval(train, sample, pad):
    """Last row is the target marker. Panel compatibility precedes target inversion.
    Returns range in endogenous TPM using linear optimization over w and z = w8 * x,
    followed by a Charnes-Cooper fractional rescaling by w8."""
    h = train.max(0)
    rad = pad * h
    low = np.maximum(0, train.min(0) - rad)
    high = np.minimum(TOTAL, h + rad)
    k = h.shape[1]
    # In TPM / TOTAL units for z. Scale marker row in each constraint individually.
    L = np.c_[low, np.zeros(len(low))]
    H = np.c_[high, np.zeros(len(high))]
    L[-1, 0] = H[-1, 0] = 0.0
    L[-1, -1] = H[-1, -1] = TOTAL
    A = np.vstack((L, -H, np.r_[-1.0, np.zeros(k - 1), 1.0]))
    b = np.r_[sample, -sample, 0.0]
    e = np.r_[np.ones(k), 0.0]
    c = np.eye(k + 1)

    def solve_linear_opt(cost, a_mat, b_vec, eq):
        return linprog(
            cost,
            A_ub=a_mat,
            b_ub=b_vec,
            A_eq=eq[None, :],
            b_eq=[1.0],
            bounds=(0, None),
            method="highs",
            options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9},
        )

    z = solve_linear_opt(c[0], A, b, e)
    if z.status == 2:
        a_panel = np.vstack((low[:-1], -high[:-1]))
        check = solve_linear_opt(np.zeros(k), a_panel, np.r_[sample[:-1], -sample[:-1]], np.ones(k))
        need(check.status in (0, 2), "Panel linear optimization failure")
        return ("panel_incompatible" if check.status == 2 else "target_incompatible", None, None)
    need(z.success, z.message)
    if z.fun <= 1e-8:
        return ("zero_possible", None, None)
    # For t = v / w8, e.t = 1 / w8, t0 = 1 and (A - b*e).t <= 0.
    F = A - b[:, None] * e

    def bound(direction):
        s = solve_linear_opt(direction * c[-1] * TOTAL, F, np.zeros(len(F)), c[0])
        need(s.success, s.message)
        v = s.x / (s.x @ e)
        need(np.max(A @ v - b) < 2e-5 and abs(v @ e - 1) < 1e-7 and v.min() > -1e-8, "Feasible point check failure")
        return s.x[-1] * TOTAL

    lo, hi = bound(1), bound(-1)
    need(lo <= hi + 1e-5, "Reversed interval")
    return "ok", lo, hi


def changed(x, t, panel_indices, m):
    out = x.copy()
    reserve = np.ones(x.size, dtype=bool)
    reserve[panel_indices] = False
    reserve[t] = False
    out[t] *= m
    factor = 1 - (out[t] - x[t]) / x[reserve].sum()
    out[reserve] *= factor
    need(factor >= 0 and abs(sum(out) - TOTAL) < 1e-5 and np.array_equal(out[panel_indices], x[panel_indices]), "Closure failure")
    return out


def lodo_study(data, ids, out):
    t = list(ids).index(TARGET)
    params = []
    cases = []
    fits = []
    ranges = []
    panels = []
    all_profiles = np.stack([np.column_stack([data[d + "_" + j] for j in T]) for d in D])
    for i, d in enumerate(D):
        test = all_profiles[i]
        train = np.delete(all_profiles, i, axis=0)
        ix = panel(train, ids)
        for r, j in enumerate(ix):
            panels.append(dict(donor=d, group=T[r // 8], rank=1 + r % 8, gene=ids[j]))
        A, B, N = test[t]
        base = test @ np.array([0.1, 0.9, 0.0])
        y0 = base[t]
        y1 = 0.225 * A + 0.7 * B
        stressed = 0.075 * A + 0.8 * B + 0.1 * N
        params.append(
            dict(
                donor=d,
                cd8=A,
                cd4=B,
                nk=N,
                start=y0,
                end=y1,
                ratio=y1 / y0,
                break_even=(y1 - B) / (A - B),
                nk_end=stressed,
                nk_ratio=stressed / y0,
                assuming_no_nk=(stressed - 0.9 * B) / (0.1 * A),
                nk_break=(stressed - y0) / (N - B),
            )
        )
        # Fixed 3 x 2 x 3 grid. Only the marker and excluded reserve depend on m.
        for w, n, m in it.product((0.10, 0.20, 0.30), (0.0, 0.10), (0.75, 1.0, 1.25)):
            q = np.array([w, 1 - w - n, n])
            ident = f"{d}-{int(100 * w)}-{int(100 * n)}-{int(100 * m)}"
            truth = sign(m - 1)
            alt = test.copy()
            alt[:, 0] = changed(test[:, 0], t, ix, m)
            y = alt @ q
            need(abs(y.sum() - TOTAL) < 1e-5 and abs(implied(y[t], q, test[t]) - m * A) < 1e-6, "Truth recovery failed")
            no_nk = (y[t] - (1 - w) * B) / w
            cases.append(
                dict(
                    case=ident,
                    donor=d,
                    w8=w,
                    nk=n,
                    m=m,
                    truth=truth,
                    y0=y0,
                    y1=y[t],
                    ratio=y[t] / y0,
                    bulk_sign=sign(y[t] - y0),
                    delta=(m - 1) * A,
                    omit_nk_m=no_nk / A,
                    omit_nk_sign=sign(no_nk - A),
                )
            )
            for k in (2, 3):
                ref = train.mean(0)[:, :k]
                need(np.linalg.matrix_rank(ref[ix]) == k, "Singular point fit")
                for method in ("simplex", "nnls"):
                    p0, e0 = fit(ref[ix], base[ix], method)
                    p1, e1 = fit(ref[ix], y[ix], method)
                    x0 = implied(y0, p0, ref[t])
                    x1 = implied(y[t], p1, ref[t])
                    verdict = "undefined" if x0 is None or x1 is None else sign(x1 - x0)
                    fits.append(
                        dict(
                            case=ident,
                            donor=d,
                            model=k,
                            method=method,
                            w8=w,
                            nk=n,
                            truth=truth,
                            fitted0=p0[0],
                            fitted1=p1[0],
                            fitted_nk=p1[2] if k == 3 else None,
                            residual0=e0,
                            residual1=e1,
                            x0=x0,
                            x1=x1,
                            point_sign=verdict,
                        )
                    )
                for pad in WIDTHS:
                    j = np.r_[ix, t]
                    x = interval(train[:, j, :k], base[j], pad)
                    z = interval(train[:, j, :k], y[j], pad)
                    low = high = inside = None
                    statuses = (x[0], z[0])
                    if any("incompatible" in u for u in statuses):
                        decision = "incompatible"
                    elif "zero_possible" in statuses:
                        decision = "zero_possible"
                    else:
                        low, high = z[1] - x[2], z[2] - x[1]
                        decision = "up" if low > 1e-5 else ("down" if high < -1e-5 else "unresolved")
                        inside = int(low - 1e-5 <= (m - 1) * A <= high + 1e-5)
                    ranges.append(
                        dict(
                            case=ident,
                            donor=d,
                            model=k,
                            pad=pad,
                            nk=n,
                            truth=truth,
                            base_status=x[0],
                            end_status=z[0],
                            x0_lo=x[1],
                            x0_hi=x[2],
                            x1_lo=z[1],
                            x1_hi=z[2],
                            delta_lo=low,
                            delta_hi=high,
                            decision=decision,
                            contains=inside,
                        )
                    )
    for name, rows in [("profiles", params), ("panel", panels), ("truth", cases), ("points", fits), ("intervals", ranges)]:
        table(out / (name + ".csv"), rows)


def pbmc(data, ids, out):
    common = sorted(
        set.intersection(
            *[{n.split("_", 1)[1] for n in data if n.startswith(d + "_") and not n.endswith("_PBMC")} for d in D]
        )
    )
    need(len(common) == 28, "Common type roster changed")
    t = list(ids).index(TARGET)
    keep = np.array([s.split(".")[0] not in ("ENSG00000153563", "ENSG00000172116") for s in ids])
    rows = []
    for name in sorted(k for k in data if k.endswith("_PBMC")):
        cohort = [d for d in D if not name.startswith(d + "_")]
        ref = np.column_stack([np.mean([data[d + "_" + cell] for d in cohort], axis=0) for cell in common])
        y = data[name]
        w, err = fit(ref[keep], y[keep], "nnls")
        rows.append(
            dict(
                sample=name,
                n_train=len(cohort),
                n_types=len(common),
                relative_l2=err,
                observed=y[t],
                predicted=ref[t] @ w,
                error_pred_minus_obs=ref[t] @ w - y[t],
            )
        )
    need(len(rows) == 13, "PBMC roster changed")
    table(out / "pbmc_check.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--raw", type=Path, default=ROOT / "raw")
    p.add_argument("--out", type=Path, default=ROOT / "rerun")
    p.add_argument("--fetch", action="store_true", help="Download missing pinned public files")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    gene, profiles = read(sources(args.raw, args.fetch), args.out)
    lodo_study(profiles, gene, args.out)
    pbmc(profiles, gene, args.out)
    print("Finished 72 digital contrasts and 13 separate PBMC checks")
