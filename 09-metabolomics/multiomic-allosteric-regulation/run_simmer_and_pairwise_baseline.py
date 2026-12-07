#!/usr/bin/env python3
"""
Recomputes all baselines directly from raw upstream files fetched by `fetch_public_inputs.py`
(`shackett/simmer/data/reactionForms.rda` and `yihuishen/metabolic_flux_regulation/.../flux_enzyme_correlation_20220128.RData`)
and asserts numerical agreement against the companion summary CSVs in `tables/`.

Dependencies: numpy, pandas, scipy, rdata (standard scientific Python stack).
Usage:
  python fetch_public_inputs.py
  python run_simmer_and_pairwise_baseline.py
  # Or pass a custom upstream checkout root containing `simmer/` and `metabolic_flux_regulation/`:
  python run_simmer_and_pairwise_baseline.py --upstream-dir /path/to/upstream_inputs
"""
import argparse, csv, math, pathlib, warnings
import numpy as np
import pandas as pd
import rdata
from scipy.optimize import minimize

warnings.filterwarnings("ignore")

ROOT = pathlib.Path(__file__).parent
TDIR = ROOT / "tables"
C6 = ["C0.05", "C0.30", "N0.05", "N0.30", "P0.05", "P0.30"]


def load_rda(path: pathlib.Path):
    parsed = rdata.parser.parse_file(str(path))
    cmap = dict(rdata.conversion.DEFAULT_CLASS_MAP)
    for k in ("srcfilecopy", "srcfile", "srcref"):
        cmap[k] = lambda obj, attrs: None
    return rdata.conversion.SimpleConverter(cmap).convert(parsed)


def scalar_str(v):
    if v is None:
        return ""
    if isinstance(v, (str, np.str_)):
        return str(v)
    return str(v[0]) if hasattr(v, "__len__") and len(v) > 0 else str(v)


def fit_point_mm_r2(flux_vals, enz_log2_mat, sub_log2_mat):
    y = np.asarray(flux_vals, dtype=float)
    y = y / (np.median(np.abs(y)) + 1e-12)
    E = np.sum(2.0 ** np.asarray(enz_log2_mat, dtype=float), axis=0)
    S_list = [2.0 ** np.asarray(s, dtype=float) for s in sub_log2_mat]
    n_s = len(S_list)

    def pred(params):
        occ = np.ones_like(y)
        for S, K in zip(S_list, 2.0 ** params[:n_s]):
            occ = occ * (S / (K + S))
        x = E * occ
        denom = float(np.dot(x, x))
        kcat = max(float(np.dot(x, y)) / denom, 0.0) if denom > 1e-15 else 0.0
        return kcat * x

    best_sse = 1e18
    for shift in (-3.0, 0.0, 3.0):
        res = minimize(lambda p: float(np.sum((y - pred(p)) ** 2)), np.full(n_s, shift),
                       method="L-BFGS-B", bounds=[(-15.0, 15.0)] * n_s)
        if res.fun < best_sse:
            best_sse = float(res.fun)
    sst = float(np.sum((y - np.mean(y)) ** 2))
    return round(1.0 - best_sse / sst if sst > 1e-12 else 0.0, 4)


def recompute_hackett_baselines(simmer_dir: pathlib.Path):
    rda_path = simmer_dir / "data" / "reactionForms.rda"
    if not rda_path.exists():
        raise FileNotFoundError(f"Missing {rda_path}; run `python fetch_public_inputs.py` first.")
    rf = load_rda(rda_path)["reactionForms"]
    by_rxn = {}
    for k, v in rf.items():
        by_rxn.setdefault(scalar_str(v["rxnID"]), []).append((str(k), v))
    for rid in by_rxn:
        by_rxn[rid].sort(key=lambda x: len(x[0]))

    with open(TDIR / "allosteric_38reactions_audit.csv", encoding="utf-8") as f:
        csv_allo = {r["reaction_id"]: r for r in csv.DictReader(f)}
    with open(TDIR / "cross_modal_24irr_hackett_audit.csv", encoding="utf-8") as f:
        csv_cm = {r["reaction_id"]: r for r in csv.DictReader(f)}

    n_checked_r2, n_checked_fva, n_checked_cm = 0, 0, 0
    for rid, items in sorted(by_rxn.items()):
        if rid not in csv_allo:
            continue
        base = items[0][1]
        flx = base["flux"]
        met = base["rxnMet"].copy()
        for _, mobj in items:
            for col in mobj["rxnMet"].columns:
                if col not in met.columns:
                    met[col] = mobj["rxnMet"][col]
        enz, stoi = base["enzymeAbund"], base["rxnStoi"]
        f_qp = [float(flx.loc[c, "standardQP"]) for c in C6]
        flipped = all(x < -1e-6 for x in f_qp)
        if flipped:
            f_qp = [-x for x in f_qp]

        # Strictly conservative hull enclosing FVAmin, FVAmax, and standardQP (all raw values > 0;
        # handles upstream inverted FVAmin > FVAmax cells such as r_0959 N0.30 cleanly)
        def strict_fva(c):
            a, b, q = float(flx.loc[c, "FVAmin"]), float(flx.loc[c, "FVAmax"]), float(flx.loc[c, "standardQP"])
            if flipped:
                a, b, q = -b, -a, -q
            lo, hi = min(a, b, q), max(a, b, q)
            assert lo > 1e-6 and hi >= lo, f"Non-positive raw FVA/QP on {rid} {c}: [{lo}, {hi}]"
            # Apply conservative +-5% minimum width buffer ONLY when positive flux hull is point-pinned
            if (hi - lo) < 1e-4 * q:
                lo, hi = lo * 0.95, hi * 1.05
            return lo, hi

        for c in C6:
            strict_fva(c)
        n_checked_fva += 1

        c0 = list(stoi.coords)[0]
        reactants = [
            str(mid) for mid, sv in zip(stoi.coords[c0].values, stoi.values)
            if ((-float(sv) if flipped else float(sv)) < 0)
            and str(mid) in met.columns
            and not pd.to_numeric(met.loc[C6, str(mid)], errors="coerce").isna().any()
        ]
        valid_enz = [ei for ei in range(enz.shape[0]) if not pd.to_numeric(enz.iloc[ei].loc[C6], errors="coerce").isna().any()]
        enz_mat = [[float(enz.iloc[ei].loc[c]) for c in C6] for ei in valid_enz]
        sub_mat = [[float(met.loc[c, m]) for c in C6] for m in reactants]
        r2_unreg = fit_point_mm_r2(f_qp, enz_mat, sub_mat)
        expected_r2 = float(csv_allo[rid]["point_fit_r2_unregulated"])
        assert abs(r2_unreg - expected_r2) <= 0.02, f"R2 mismatch on {rid}: recomputed {r2_unreg} vs CSV {expected_r2}"
        n_checked_r2 += 1

        # Verify raw observed flux fold-change bounds match Section 3's aligned CSV for all 24 irreversible reactions
        if rid in csv_cm:
            ca, cb = [s.strip() for s in csv_cm[rid]["condition_pair"].split("->")]
            fa_lo, fa_hi = strict_fva(ca)
            fb_lo, fb_hi = strict_fva(cb)
            dv_lo = math.log2(fb_lo / fa_hi)
            dv_hi = math.log2(fb_hi / fa_lo)
            assert abs(dv_lo - float(csv_cm[rid]["fluxomics_log2_95ci_lo"])) <= 0.02, f"dv_lo mismatch on {rid}"
            assert abs(dv_hi - float(csv_cm[rid]["fluxomics_log2_95ci_hi"])) <= 0.02, f"dv_hi mismatch on {rid}"
            # Verify exact Section 2 <-> Section 3 fold-shortfall identity
            assert abs(float(csv_cm[rid]["unexplained_fold_lb"]) - float(csv_allo[rid]["max_forced_fold_95ci"])) <= 0.02, f"Sec2/Sec3 fold mismatch on {rid}"
            n_checked_cm += 1

    print(f"[PASS] Verified raw oriented FVAmin > 0 across all 6 conditions for {n_checked_fva}/38 reactions")
    print(f"[PASS] Recomputed Hackett et al. (2016) raw point-fit MM R^2 for {n_checked_r2}/38 reactions — matches tables/allosteric_38reactions_audit.csv")
    print(f"[PASS] Verified raw FVA flux fold bounds & exact Section 2/3 fold identity for {n_checked_cm}/24 irreversible reactions — matches tables/cross_modal_24irr_hackett_audit.csv")


def recompute_shen_baselines(shen_dir: pathlib.Path):
    r_path = shen_dir / "Sace_Isor_flux_regulation" / "flux_enzyme_correlation_20220128.RData"
    if not r_path.exists():
        raise FileNotFoundError(f"Missing {r_path}; run `python fetch_public_inputs.py` first.")
    d = load_rda(r_path)
    g = d["group.SC"]
    sub = g[(g["strain"] == "FY4") & (g["condition"].isin(["C4", "P4", "N4"])) & (g["geneID"].isin(["YAL038W", "YBL099W"]))].copy()
    sub["nmol_gDW"] = (0.50 * sub["f"].astype(float) / (110.0 * sub["Length"].astype(float))) * 1e9
    inv = {}
    for cond in ("C4", "P4", "N4"):
        cdc19 = float(sub[(sub["condition"] == cond) & (sub["geneID"] == "YAL038W")]["nmol_gDW"].mean())
        atps = float(sub[(sub["condition"] == cond) & (sub["geneID"] == "YBL099W")]["nmol_gDW"].mean()) / 3.0
        inv[cond] = (cdc19, atps)

    conv = 3600.0 / 1e6
    totals = [(c * 43.0 + a * 495.0) * conv for c, a in inv.values()]
    poss, adap = max(totals), min(totals)
    comm = (min(c for c, _ in inv.values()) * 43.0 + min(a for _, a in inv.values()) * 495.0) * conv
    assert abs(poss - 54.94) < 0.1 and abs(adap - 40.92) < 0.1 and abs(comm - 30.29) < 0.1

    with open(TDIR / "calibrated_atp_capacity_ladder.csv", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            t_mmol = float(row["target_atp_mmol_gDW_h"])
            assert (poss >= t_mmol) == (row["optimistic_possible"] == "Met")
            assert (adap >= t_mmol) == (row["adaptive_robust"] == "Met")
            assert (comm >= t_mmol) == (row["single_plan_committed"] == "Met")
    print(f"[PASS] Recomputed Shen et al. (2024) raw FY4 D=0.28 h^-1 inventories & ATP ceilings ({poss:.2f} / {adap:.2f} / {comm:.2f} mmol/gDW/h) — matches tables/calibrated_atp_capacity_ladder.csv")


def main():
    ap = argparse.ArgumentParser(description="Recompute Hackett (2016) & Shen (2024) baselines from raw upstream files.")
    ap.add_argument("--upstream-dir", type=pathlib.Path, default=ROOT / "upstream_inputs",
                    help="Directory containing `simmer/` and `metabolic_flux_regulation/` (default: ./upstream_inputs)")
    args = ap.parse_args()
    recompute_hackett_baselines(args.upstream_dir / "simmer")
    recompute_shen_baselines(args.upstream_dir / "metabolic_flux_regulation")


if __name__ == "__main__":
    main()
