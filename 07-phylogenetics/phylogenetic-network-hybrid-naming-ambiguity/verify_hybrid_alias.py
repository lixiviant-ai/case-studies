#!/usr/bin/env python3
"""Zero-dependency verifier for phylogenetic network hybrid-naming ambiguity on Heliconius.

Recomputes every headline result directly from frozen sanitized CSV tables derived from
Edelman et al. (2019, Science 366:594-599; Dryad 10.5061/dryad.b7bj832 / Zenodo 5039535,
CC0-1.0) — or directly from the raw 50 kb sliding-window gene trees via `--trees-tsv`:

1. All 35 empirical quartet concordance factors across 9,355 autosomal (chr1-20) and 481
   Z-chromosome (chr21) 50 kb gene trees: verifies 7/35 majority-topology flips between
   autosomes and Z-chr21, with 7/7 (7/20) containing Hpar and 0/15 excluding Hpar.
2. Exact 4-cycle hybrid-naming tie on (HmelRef, Hbes, Hpar, Etal) across 9,355 autosomal
   windows: all four candidate hybrid placements around circular order
   HmelRef - Hpar - Hbes - Etal reproduce the observed quartet concordance factors
   and multinomial log-pseudolikelihood to machine precision (Max |Delta CF| < 1e-15,
   Delta logL = 0.000000).
3. Five-port + Z-chromosome tie-breaker on (HmelRef, Hbes, Hnum, Hpar, Etal): deleting
   each candidate hybrid leaf and computing exact pure-MSC quartet tree deviance shows
   deleting Hpar uniquely minimizes tree deviance on both autosomes and Z-chr21 (0.05 vs.
   13.17 to 328.29 for all other candidates, including 328.29 for Squirrel's HmelRef call).
4. Cross-checks frozen baseline summary tables (HyDe, Squirrel, Patterson ABBA-BABA),
   sanitized Lixiviant workflow tables (phylo.network.trees, phylo.msc.audit,
   phylo.network.dna), and optional SHA-256 manifest if present.
"""
import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

TAXA7 = ["HmelRef", "Hcyd", "Htim", "Hbes", "Hnum", "Hpar", "Etal"]
INGROUPS = ["HmelRef", "Hcyd", "Htim", "Hbes", "Hnum", "Hpar"]
CORE_QUARTET = ("HmelRef", "Hbes", "Hpar", "Etal")

# Circular order of 5-port cycle: [Hpar, HmelRef, Etal, Hbes, Hnum]
# Deleting each port leaves the remaining 4-taxon quartet and predicts a specific pure-tree split index
# in taxon-list order (ab|cd = 0, ac|bd = 1, ad|bc = 2).
FIVE_PORT_TOPOLOGY = [
    ("Hpar",    ("HmelRef", "Hbes", "Hnum", "Etal"), 2, "HmelRef,Etal|Hbes,Hnum"),
    ("Etal",    ("HmelRef", "Hbes", "Hnum", "Hpar"), 2, "HmelRef,Hpar|Hbes,Hnum"),
    ("Hnum",    ("HmelRef", "Hbes", "Hpar", "Etal"), 1, "HmelRef,Hpar|Hbes,Etal"),
    ("Hbes",    ("HmelRef", "Hnum", "Hpar", "Etal"), 2, "HmelRef,Etal|Hnum,Hpar"),
    ("HmelRef", ("Hbes", "Hnum", "Hpar", "Etal"),    2, "Hbes,Etal|Hnum,Hpar"),
]


class _Node:
    __slots__ = ("name", "children")

    def __init__(self, name=None):
        self.name = name
        self.children = []


def _parse_newick(text: str) -> _Node:
    s = text.strip()
    if s.endswith(";"):
        s = s[:-1]
    tokens = re.findall(r"\(|\)|,|[^(),;]+", s)
    root = _Node()
    stack = [root]
    cur = root
    for tok in tokens:
        if tok == "(":
            ch = _Node()
            cur.children.append(ch)
            stack.append(cur)
            cur = ch
        elif tok == ",":
            ch = _Node()
            stack[-1].children.append(ch)
            cur = ch
        elif tok == ")":
            cur = stack.pop()
        else:
            lbl = tok.split(":", 1)[0].strip()
            if lbl and not cur.children:
                cur.name = lbl
    return root


def _collect_splits(node: _Node, t_idx: dict, splits: set) -> int:
    if not node.children:
        return (1 << t_idx[node.name]) if node.name in t_idx else 0
    mask = 0
    for ch in node.children:
        mask |= _collect_splits(ch, t_idx, splits)
    if mask:
        splits.add(mask)
    return mask


def load_quartet_counts_from_trees(trees_tsv: Path) -> dict[tuple[str, str, str, str], tuple[tuple[int, int, int], tuple[int, int, int]]]:
    t_idx = {t: i for i, t in enumerate(TAXA7)}
    full_mask = (1 << len(TAXA7)) - 1
    q4_list = list(combinations(TAXA7, 4))
    qcf_auto, qcf_z = defaultdict(Counter), defaultdict(Counter)
    for ln in trees_tsv.read_text(encoding="utf-8").splitlines():
        parts = ln.strip().split(None, 1)
        if len(parts) != 2:
            continue
        ch = parts[0].split("_")[0]
        is_z = ch == "chr21"
        is_auto = ch.startswith("chr") and ch[3:].isdigit() and 1 <= int(ch[3:]) <= 20
        if not (is_z or is_auto):
            continue
        tr = _parse_newick(parts[1])
        splits = set()
        if _collect_splits(tr, t_idx, splits) != full_mask:
            continue
        splits.discard(full_mask)
        target = qcf_z if is_z else qcf_auto
        for q in q4_list:
            ia, ib, ic, id_ = (t_idx[x] for x in q)
            qm = (1 << ia) | (1 << ib) | (1 << ic) | (1 << id_)
            pairs = (
                ((1 << ia) | (1 << ib), (1 << ic) | (1 << id_)),
                ((1 << ia) | (1 << ic), (1 << ib) | (1 << id_)),
                ((1 << ia) | (1 << id_), (1 << ib) | (1 << ic)),
            )
            for sp in splits:
                s = sp & qm
                for k, (m1, m2) in enumerate(pairs):
                    if s == m1 or s == m2:
                        target[q][k] += 1
                        break
                else:
                    continue
                break
    return {
        q: (
            (qcf_auto[q][0], qcf_auto[q][1], qcf_auto[q][2]),
            (qcf_z[q][0], qcf_z[q][1], qcf_z[q][2]),
        )
        for q in q4_list
    }


def load_quartet_counts_from_csv(csv_path: Path) -> dict[tuple[str, str, str, str], tuple[tuple[int, int, int], tuple[int, int, int]]]:
    out = {}
    with open(csv_path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            q = (row["taxon1"], row["taxon2"], row["taxon3"], row["taxon4"])
            ca = (int(row["auto_count_01_23"]), int(row["auto_count_02_13"]), int(row["auto_count_03_12"]))
            cz = (int(row["z_count_01_23"]), int(row["z_count_02_13"]), int(row["z_count_03_12"]))
            out[q] = (ca, cz)
    return out


def canonical_split(pair_a: tuple[str, str], taxa4: tuple[str, str, str, str]) -> int:
    """Return split index in {0: ab|cd, 1: ac|bd, 2: ad|bc} for a 4-taxon cherry pair_a."""
    a, b, c, d = taxa4
    s = frozenset(pair_a)
    for idx, (p1, p2) in enumerate([
        (frozenset((a, b)), frozenset((c, d))),
        (frozenset((a, c)), frozenset((b, d))),
        (frozenset((a, d)), frozenset((b, c))),
    ]):
        if s == p1 or s == p2:
            return idx
    raise ValueError(f"Invalid cherry {pair_a} for quartet {taxa4}")


def displayed_tree_msc_cfs(major_split_idx: int, branch_cu: float) -> tuple[float, float, float]:
    """Exact MSC quartet concordance factors for a single 4-taxon species tree with
    internal branch length `branch_cu` coalescent units."""
    z = math.exp(-branch_cu)
    p_maj = 1.0 - 2.0 * z / 3.0
    p_min = z / 3.0
    return tuple(p_maj if i == major_split_idx else p_min for i in range(3))


def four_cycle_candidate_cfs(
    taxa4: tuple[str, str, str, str],
    hybrid: str,
    parent1: str,
    gamma1: float,
    parent2: str,
    t1: float,
    t2: float,
) -> tuple[tuple[float, float, float], int, int]:
    """Derive expected MSC quartet CFs directly from a candidate 4-cycle topology:
    deleting parent2's reticulation edge pairs (hybrid, parent1) with probability gamma1;
    deleting parent1's reticulation edge pairs (hybrid, parent2) with probability (1 - gamma1)."""
    split1 = canonical_split((hybrid, parent1), taxa4)
    split2 = canonical_split((hybrid, parent2), taxa4)
    cf1 = displayed_tree_msc_cfs(split1, t1)
    cf2 = displayed_tree_msc_cfs(split2, t2)
    mixed = tuple(gamma1 * a + (1.0 - gamma1) * b for a, b in zip(cf1, cf2))
    return mixed, split1, split2


def multinomial_ll(counts: tuple[int, int, int], probs: tuple[float, float, float]) -> float:
    return sum(c * math.log(p) for c, p in zip(counts, probs) if c > 0)


def tree_msc_deviance(counts: tuple[int, int, int], major_idx: int) -> tuple[float, float]:
    """Exact 2 * Delta logL between saturated multinomial and a pure MSC quartet tree
    whose major split is major_idx (forcing p_major >= 1/3 and equal minor CFs)."""
    tot = sum(counts)
    p_obs = tuple(c / tot for c in counts)
    ll_sat = multinomial_ll(counts, p_obs)
    p_maj = max(1.0 / 3.0, counts[major_idx] / tot)
    p_min = (1.0 - p_maj) / 2.0
    probs = tuple(p_maj if i == major_idx else p_min for i in range(3))
    ll_tree = multinomial_ll(counts, probs)
    return 2.0 * (ll_sat - ll_tree), counts[major_idx] / tot


def minor_chi2(counts: tuple[int, int, int]) -> float:
    s = sorted(counts)
    m1, m2 = s[0], s[1]
    return ((m2 - m1) ** 2) / (m1 + m2) if (m1 + m2) > 0 else 0.0


def verify_sha256_manifest(manifest_path: Path, base_dir: Path) -> int:
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    files = data.get("sanitized_tables", data.get("files", []))
    checked = 0
    for item in files:
        rel = item["file"]
        candidates = (base_dir / rel, manifest_path.parent / rel, base_dir / "summary_tables" / rel)
        p = next((c for c in candidates if c.is_file()), None)
        if p is None:
            continue
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        assert h == item["sha256"], f"SHA-256 mismatch for {rel}: got {h}, expected {item['sha256']}"
        checked += 1
    return checked


def resolve_table(base_dir: Path, name: str) -> Path:
    for cand in (base_dir / name, base_dir / "summary_tables" / name):
        if cand.exists():
            return cand
    raise FileNotFoundError(f"Required table {name} not found under {base_dir}")


def resolve_optional_table(base_dir: Path, *names: str) -> Path | None:
    for name in names:
        for cand in (base_dir / name, base_dir / "summary_tables" / name):
            if cand.exists():
                return cand
    return None


def main() -> None:
    ap = argparse.ArgumentParser(description="Zero-dependency verifier for Heliconius hybrid-naming ambiguity.")
    ap.add_argument("--data-dir", type=Path, default=Path(__file__).resolve().parent,
                    help="Directory containing frozen sanitized tables (or summary_tables/ subfolder).")
    ap.add_argument("--trees-tsv", type=Path, default=None,
                    help="Optional path to raw melpomeneClade.50KBSliding.allTrees.nwk.tsv for full tree-file recomputation.")
    args = ap.parse_args()

    if args.trees_tsv is not None:
        qcounts = load_quartet_counts_from_trees(args.trees_tsv)
        source_label = f"raw 50 kb gene trees ({args.trees_tsv.name})"
    else:
        csv_path = resolve_table(args.data_dir, "quartet_counts_exact_35.csv")
        qcounts = load_quartet_counts_from_csv(csv_path)
        source_label = f"frozen table ({csv_path.name})"

    assert len(qcounts) == 35, f"Expected 35 quartets, got {len(qcounts)}"
    auto_totals = {sum(v[0]) for v in qcounts.values()}
    z_totals = {sum(v[1]) for v in qcounts.values()}
    assert len(auto_totals) == 1 and len(z_totals) == 1
    n_auto = next(iter(auto_totals))
    n_z = next(iter(z_totals))

    # Part 1: All-35 quartet Auto vs Z-chr21 majority-topology flips
    flips = []
    with_hpar_total = 0
    without_hpar_total = 0
    for q, (ca, cz) in qcounts.items():
        has_hpar = "Hpar" in q
        if has_hpar:
            with_hpar_total += 1
        else:
            without_hpar_total += 1
        if max(range(3), key=lambda k: ca[k]) != max(range(3), key=lambda k: cz[k]):
            flips.append(q)
    flips_with_hpar = sum("Hpar" in q for q in flips)
    flips_without_hpar = sum("Hpar" not in q for q in flips)

    print(f"=== PART 1: ALL-35 QUARTET SCAN ({source_label}) ===")
    print(f"  Windows parsed: {n_auto:,d} autosomal (chr1-20), {n_z:,d} Z-chromosome (chr21)")
    print(f"  Majority-topology flips (Auto vs Z-chr21): {len(flips)}/35")
    print(f"    Containing Hpar: {flips_with_hpar}/{with_hpar_total} ({flips_with_hpar}/{len(flips)} of all flips)")
    print(f"    Excluding  Hpar: {flips_without_hpar}/{without_hpar_total}")
    assert n_auto == 9355 and n_z == 481
    assert len(flips) == 7 and flips_with_hpar == 7 and flips_without_hpar == 0

    # Part 2: Exact 4-cycle hybrid-naming tie on (HmelRef, Hbes, Hpar, Etal)
    obs_auto_core = qcounts[CORE_QUARTET][0]
    obs_cf = tuple(c / n_auto for c in obs_auto_core)
    obs_ll = multinomial_ll(obs_auto_core, obs_cf)
    core_chi2 = minor_chi2(obs_auto_core)
    z_param = 3.0 * obs_cf[0]
    t_param = -math.log(z_param)
    gamma_t1 = (obs_cf[1] - obs_cf[0]) / (1.0 - z_param)

    print("\n=== PART 2: EXACT 4-CYCLE HYBRID-NAMING TIE ON (HmelRef, Hbes, Hpar, Etal) ===")
    print(f"  Observed autosomal counts (n={n_auto:,d}): {obs_auto_core} | minor chi2 = {core_chi2:.1f}")
    print(f"  Observed CFs (diag, mel+par, bes+par) = ({obs_cf[0]:.6f}, {obs_cf[1]:.6f}, {obs_cf[2]:.6f})")
    print(f"  Fitted MSC parameters: t = {t_param:.6f} CU (e^-t = {z_param:.6f}), gamma_tree1 = {gamma_t1:.6f}")

    candidates = [
        ("Candidate A: Hpar hybrid    (parents: HmelRef, Hbes)", "Hpar",    "HmelRef", gamma_t1,       "Hbes", t_param, t_param),
        ("Candidate B: Hbes hybrid    (parents: Hpar, Etal)",    "Hbes",    "Hpar",    1.0 - gamma_t1, "Etal", t_param, t_param),
        ("Candidate C: HmelRef hybrid (parents: Hpar, Etal)",    "HmelRef", "Hpar",    gamma_t1,       "Etal", t_param, t_param),
        ("Candidate D: Etal hybrid    (parents: HmelRef, Hbes)", "Etal",    "HmelRef", 1.0 - gamma_t1, "Hbes", t_param, t_param),
    ]
    max_cf_err = 0.0
    max_ll_err = 0.0
    for label, hyb, p1, w1, p2, t1, t2 in candidates:
        pred, sp1, sp2 = four_cycle_candidate_cfs(CORE_QUARTET, hyb, p1, w1, p2, t1, t2)
        assert {sp1, sp2} == {1, 2}, f"Displayed splits mismatch for {label}: {(sp1, sp2)}"
        ll = multinomial_ll(obs_auto_core, pred)
        cf_err = max(abs(a - b) for a, b in zip(pred, obs_cf))
        ll_err = abs(ll - obs_ll)
        max_cf_err = max(max_cf_err, cf_err)
        max_ll_err = max(max_ll_err, ll_err)
        print(f"  {label}: CFs=({pred[0]:.6f},{pred[1]:.6f},{pred[2]:.6f}) | logL={ll:.6f} | |Delta logL|={ll_err:.2e}")

    assert max_cf_err < 1e-12 and max_ll_err < 1e-10
    print(f"  PASS: All 4 candidate hybrid leaves achieve identical CFs (max err {max_cf_err:.2e}) and logL ({obs_ll:.6f}, max err {max_ll_err:.2e}).")

    # Part 3: Five-port + Z-chromosome chr21 tie-breaker
    print("\n=== PART 3: 5-PORT (+Hnum) + Z-CHROMOSOME chr21 TIE-BREAKER ===")
    print(f"  {'Dropped':<10s} {'Remaining quartet':<32s} {'Auto CF':>8s} {'Auto Dev':>10s} {'Z-chr CF':>9s} {'Z-chr Dev':>10s}")
    dev_by_hyb = {}
    for hyb, q_rem, maj_idx, split_lbl in FIVE_PORT_TOPOLOGY:
        c_auto, c_z = qcounts[q_rem]
        da, pa = tree_msc_deviance(c_auto, maj_idx)
        dz, pz = tree_msc_deviance(c_z, maj_idx)
        dev_by_hyb[hyb] = (da, dz)
        print(f"  {hyb:<10s} {','.join(q_rem):<32s} {pa:8.4f} {da:10.2f} {pz:9.4f} {dz:10.2f}")

    other_auto_min = min(v[0] for k, v in dev_by_hyb.items() if k != "Hpar")
    other_z_min = min(v[1] for k, v in dev_by_hyb.items() if k != "Hpar")
    assert dev_by_hyb["Hpar"][0] < other_auto_min
    assert dev_by_hyb["Hpar"][1] < 0.1 and other_z_min > 10.0
    print(f"  PASS: Deleting Hpar uniquely minimizes pure-tree deviance on autosomes ({dev_by_hyb['Hpar'][0]:.2f} vs >= {other_auto_min:.2f}) and Z-chr21 ({dev_by_hyb['Hpar'][1]:.2f} vs >= {other_z_min:.2f}; HmelRef = {dev_by_hyb['HmelRef'][1]:.2f}).")

    # Part 4: Verify baseline summary CSVs
    hyde_p = resolve_table(args.data_dir, "hyde_significant_triplets.csv")
    sq_p = resolve_table(args.data_dir, "squirrel_hybrid_flips.csv")
    ab_p = resolve_table(args.data_dir, "abba_baba_autosome_vs_z.csv")

    with open(hyde_p, encoding="utf-8") as f:
        hyde_rows = list(csv.DictReader(f))
    hyde_auto = [r for r in hyde_rows if r["partition"] == "Autosomes_chr1_20"]
    hyde_z = [r for r in hyde_rows if r["partition"] == "Z_chromosome_chr21"]
    hyde_auto_hybs = sorted({r["called_hybrid"] for r in hyde_auto})

    with open(sq_p, encoding="utf-8") as f:
        sq_rows = list(csv.DictReader(f))
    sq_auto_hybs = sorted({r["called_hybrid"] for r in sq_rows if r["partition_sampling"].startswith("Autosomes") and int(r["reticulation_count"]) > 0})
    sq_z_retics = sum(int(r["reticulation_count"]) for r in sq_rows if r["partition_sampling"] == "Z_chromosome_chr21")
    combined_auto_calls = sorted(set(hyde_auto_hybs) | set(sq_auto_hybs))

    with open(ab_p, encoding="utf-8") as f:
        ab_rows = list(csv.DictReader(f))
    sign_flips = [r for r in ab_rows if r["sign_reversed_auto_vs_z"] == "yes"]

    print("\n=== PART 4: FROZEN BASELINE TABLE CROSS-CHECKS ===")
    print(f"  HyDe v1.0.2 Bonferroni-sig triplets: {len(hyde_auto)}/60 Auto ({hyde_auto_hybs}), {len(hyde_z)}/60 Z-chr21")
    print(f"  Squirrel v2.0.1 Auto hybrid calls: {sq_auto_hybs} | Z-chr21 reticulations across 12 subsets: {sq_z_retics}")
    print(f"  Combined Auto named hybrid calls (HyDe + Squirrel): {len(combined_auto_calls)} ({combined_auto_calls})")
    print(f"  ABBA-BABA sign reversals Auto vs Z-chr21: {len(sign_flips)} ({[(r['P1'], r['P2'], r['P3']) for r in sign_flips]})")
    assert len(hyde_auto) == 17 and len(hyde_z) == 8
    assert sq_z_retics == 0
    assert set(INGROUPS).issubset(set(combined_auto_calls)) and "Hnum+Hpar" in combined_auto_calls

    # Part 5: Cross-check sanitized live Lixiviant workflow tables if present
    nt_p = resolve_optional_table(args.data_dir, "lixiviant_network_trees_audit.csv")
    msc_p = resolve_optional_table(args.data_dir, "lixiviant_msc_audit.csv")
    dna_p = resolve_optional_table(args.data_dir, "lixiviant_network_dna_audit.csv")
    if nt_p and msc_p and dna_p:
        with open(nt_p, encoding="utf-8") as f:
            nt_rows = list(csv.DictReader(f))
        with open(msc_p, encoding="utf-8") as f:
            msc_rows = list(csv.DictReader(f))
        with open(dna_p, encoding="utf-8") as f:
            dna_rows = list(csv.DictReader(f))
        live_ids = {r["workflow_id"] for r in nt_rows + msc_rows + dna_rows}
        assert live_ids == {"phylo.network.trees", "phylo.msc.audit", "phylo.network.dna"}, f"Unexpected workflow IDs: {live_ids}"

        by_nt = {r["run_id"]: r for r in nt_rows}
        assert by_nt["A2_trees_zchr21_7tax_481"]["emitted_enewick"] == "(((Hcyd,Htim),HmelRef),(Hbes,Hnum),Etal,Hpar);"
        assert by_nt["A5_trees_zchr21_6tax_noHpar_481"]["emitted_enewick"] == "(((Hcyd,Htim),HmelRef),(Hbes,Hnum),Etal);"
        assert by_nt["A6_ctrl_pure_msc_7tax_2000"]["locked_scaffold_cuts"] == "4"
        assert all(by_nt[k]["conflicts"] == "0" and "#H1" in by_nt[k]["emitted_enewick"]
                   for k in ("Q4a_4port_typed_Hpar", "Q4b_4port_typed_Hbes", "Q4c_4port_typed_melcyd", "Q4d_4port_typed_Etal"))
        assert by_nt["Q5_4port_conflict_Hpar_vs_Hbes"]["conflicts"] == "1"
        assert by_nt["Q6_5port_Hpar_cycle"]["conflicts"] == "0" and "('Hpar')#H1" in by_nt["Q6_5port_Hpar_cycle"]["emitted_enewick"]
        assert by_nt["Q7_5port_conflict_HmelRef_Squirrel"]["conflicts"] == "1"

        msc_single_auto_hpar = [r for r in msc_rows if r["evaluation_mode"] == "single_tuple_alpha_0.05" and r["partition"] == "Autosomes (chr1-20)" and r["contains_Hpar"] == "yes"]
        msc_single_auto_no = [r for r in msc_rows if r["evaluation_mode"] == "single_tuple_alpha_0.05" and r["partition"] == "Autosomes (chr1-20)" and r["contains_Hpar"] == "no"]
        msc_z_all = [r for r in msc_rows if r["partition"] == "Z chromosome (chr21)"]
        msc_null = [r for r in msc_rows if "Synthetic pure MSC" in r["partition"]]
        assert len(msc_single_auto_hpar) == 3 and all(r["reject_pure_tree_ils"] == "yes" for r in msc_single_auto_hpar)
        assert len(msc_single_auto_no) == 1 and msc_single_auto_no[0]["reject_pure_tree_ils"] == "no"
        assert all(r["reject_pure_tree_ils"] == "no" for r in msc_z_all)
        assert all(r["reject_pure_tree_ils"] == "no" for r in msc_null)

        print("\n=== PART 5: LIVE LIXIVIANT SANITIZED TABLE CROSS-CHECKS ===")
        print(f"  Live workflow IDs verified: {sorted(live_ids)}")
        print(f"  phylo.network.trees: {len(nt_rows)} runs (4/4 typed 4-cycle aliases conflict-free; 5-port Hpar locked; Squirrel HmelRef & mixed-vote conflicts flagged; pure-tree 7-tax locks 4/4 cuts)")
        print(f"  phylo.msc.audit: 3/3 autosomal Hpar single-tuples reject pure-tree ILS (0/1 no-Hpar, 0/{len(msc_z_all)} Z-chr21, 0/{len(msc_null)} synthetic pure-MSC null)")
        print(f"  phylo.network.dna: {len(dna_rows)} runs (0 guessed hybrids on Heliconius; divergent JC69 control eliminates wrong splits on 1/5 quartets)")

    sweep_p = resolve_optional_table(args.data_dir, "lixiviant_msc_null_sweep_summary.csv")
    if sweep_p:
        with open(sweep_p, encoding="utf-8") as f:
            sw_rows = list(csv.DictReader(f))
        by_sw = {r["run_id"]: r for r in sw_rows}
        assert by_sw["B3_msc_ctrl_pure_7tax_all21"]["tuples_rejected"] == "0" and by_sw["B3_msc_ctrl_pure_7tax_all21"]["tuples_evaluated"] == "21"
        assert by_sw["B9_msc_ctrl_pure5_30orders"]["tuples_rejected"] == "0" and by_sw["B9_msc_ctrl_pure5_30orders"]["tuples_evaluated"] == "30"
        print(f"  phylo.msc.audit null sweeps: {len(sw_rows)} verified batch runs (pure-MSC null: 0/21 all-subsets, 0/30 all-orders)")

    manifest_p = resolve_optional_table(args.data_dir, "sha256_manifest.json")
    if manifest_p:
        n_chk = verify_sha256_manifest(manifest_p, args.data_dir)
        print(f"\n  SHA-256 manifest verified: {n_chk} file(s) exact match.")


if __name__ == "__main__":
    main()
