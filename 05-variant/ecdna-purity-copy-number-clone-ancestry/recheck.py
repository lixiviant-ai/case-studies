"""Public table checks for the Lixiviant ecDNA decision guide. Python 3.9+.
Local descriptive arithmetic only. No network, uploads, API jobs, or raw data required.
See DATA_PROVENANCE.md for attribution, scope, and the optional public checkout.
"""
import argparse
import csv
import hashlib
import io
import json
import math
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(value, label):
    if not value:
        raise ValueError("Check failed: " + label)


def one(rows, **filters):
    chosen = [r for r in rows if all(r[k] == v for k, v in filters.items())]
    check(len(chosen) == 1, f"{filters} selected {len(chosen)} rows")
    return chosen[0]


def write_csv(out, stem, columns, rows):
    with (out / (stem + ".csv")).open("w", newline="", encoding="utf8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(columns.split())
        w.writerows(rows)


def wilson(k, n):
    z = 1.959963984540054
    v = k / n
    a = v + z * z / (2 * n)
    b = z * math.sqrt(v * (1 - v) / n + z * z / (4 * n * n))
    return ((a - b) / (1 + z * z / n), v, (a + b) / (1 + z * z / n))


def check_dosage(out):
    """Original hypothetical samples. Target copies are distinct from molecule counts."""
    total, tumour, marker_positive = 1000, 600, 300
    rows = []
    for name, carriers, dose in [
        ("first", 150, 16),
        ("second_fewer", 75, 16),
        ("second_same", 150, 8),
        ("second_more", 300, 4),
    ]:
        check(0 < carriers <= marker_positive <= tumour <= total, "synthetic carrier capacity")
        copies = dose * carriers
        mean = (2 * total + copies) / total
        vaf = marker_positive / (2 * total)
        check(vaf == 0.15 and mean == (4.4 if name == "first" else 3.2), "synthetic observations")
        rows.append([name, total, tumour, marker_positive, vaf, carriers, dose, copies, mean, carriers / tumour])
    check([r[-1] for r in rows] == [0.25, 0.125, 0.25, 0.50], "synthetic carrier shares")
    write_csv(
        out,
        "hypothetical_dosage",
        "scenario all_cells tumour_cells lineage_cells lineage_marker_vaf ecdna_carriers extra_copies_per_carrier extra_copies mean_target_copies_per_cell carrier_fraction_in_cancer",
        rows,
    )
    print("Hypothetical dosage check passed. Three second samples have the same mean target copy number.")


def check_cases(out):
    with (HERE / "selected_counts.csv").open(encoding="utf8", newline="") as f:
        counts = list(csv.DictReader(f))
    check(len(counts) == 4, "four selected p2 rows")
    local = {}
    vaf = {}
    for marker in ("ESRRG", "GLIS3"):
        for region in ("ro1", "ro2"):
            r = one(counts, marker=marker, region=region)
            p = float(r["purity"])
            c = int(r["major"]) + int(r["minor"])
            k, n = int(r["alt"]), int(r["depth"])
            check(0 < p <= 1 and 0 < k < n and int(r["major"]) >= 2, "valid selected counts")
            v = wilson(k, n)
            vaf[marker, region] = v
            scale = (2 * (1 - p) + p * c) / p
            for m in (1, 2):
                local[marker, region, m] = tuple(q * scale / m for q in v)
    differences = []
    for marker, m2 in (("ESRRG", 2), ("ESRRG", 1), ("GLIS3", 2)):
        a, b = local[marker, "ro1", 2], local[marker, "ro2", m2]
        check(0 < min(a + b) and max(a + b) < 1, "no silent clipping in displayed cases")
        lo, point, hi = b[0] - a[2], b[1] - a[1], b[2] - a[0]
        check(lo <= point <= hi, "ordered envelopes")
        check(lo > 0 if m2 == 1 else hi < 0, "direction over marginal Wilson rectangle")
        differences.append([marker, 2, m2, *(f"{x:.8f}" for x in (a[1], b[1], point, lo, hi))])
    check(
        [round(float(r[5]) * 100, 1) for r in differences] == [-17.9, 14.4, -40.0],
        "displayed percentage points",
    )
    check(local["ESRRG", "ro1", 1][1] > 1, "infeasible point estimate retained as diagnostic")
    write_csv(
        out,
        "regional_contrasts",
        "marker m_ro1 m_ro2 f_ro1 f_ro2 ro2_minus_ro1 rectangle_low rectangle_high",
        differences,
    )
    mixes = []
    for region in ("ro1", "ro2"):
        x, y = (local[m, region, 2][1] for m in ("ESRRG", "GLIS3"))
        for name, cells in (("nested", (1 - x, x - y, 0.0, y)), ("separate", (1 - x - y, x, y, 0.0))):
            check(min(cells) >= 0 and abs(sum(cells) - 1) < 1e-12, "valid cell shares")
            neither, only_x, only_y, both = cells
            for marker, f in [("ESRRG", only_x + both), ("GLIS3", only_y + both)]:
                r = one(counts, marker=marker, region=region)
                p = float(r["purity"])
                c = int(r["major"]) + int(r["minor"])
                predicted = 2 * p * f / (2 * (1 - p) + p * c)
                check(abs(predicted - int(r["alt"]) / int(r["depth"])) < 1e-12, "forward VAF")
            mixes.append([region, name, *(f"{c:.8f}" for c in cells)])
    write_csv(out, "same_bulk_mixtures", "region arrangement neither ESRRG_only GLIS3_only both", mixes)
    x1, y1 = (vaf[m, "ro1"] for m in ("ESRRG", "GLIS3"))
    thresholds = [(x + y) / (1 - x - 2 * y) for x, y in zip(x1, y1)]

    def occupies(p, i):
        return x1[i] * (1 + 1 / p) + y1[i] * (2 + 1 / p)

    check(
        abs(occupies(thresholds[1], 1) - 1) < 1e-12
        and occupies(0.45, 0) < 1 < occupies(0.45, 1)
        and occupies(0.496, 1) < 1,
        "purity sensitivity to count uncertainty",
    )
    write_csv(
        out,
        "purity_sensitivity",
        "read_fractions cutoff_ro1_purity sum_at_0.45 sum_at_0.496",
        [
            [label, f"{thresholds[i]:.8f}", f"{occupies(0.45, i):.8f}", f"{occupies(0.496, i):.8f}"]
            for i, label in enumerate(("both_marginal_lower", "observed", "both_marginal_upper"))
        ],
    )
    print("Local checks passed. Two opposite ESRRG contrasts and four mixture rows reproduce the example.")
    return counts


def check_public(root, counts, out):
    manifest = json.loads((HERE / "sources.json").read_text(encoding="utf8"))
    tables = {}
    for name, file in manifest["files"].items():
        content = (root / file["path"]).read_bytes()
        check(hashlib.sha256(content).hexdigest() == file["sha256"], "source digest " + name)
        tables[name] = list(csv.DictReader(io.StringIO(content.decode("utf-8-sig"), newline="")))
    check(len(tables) == 10, "all source tables")
    for r in counts:
        a = one(
            tables["focal_loci_raw_read_counts"],
            cohort="HGSOC p2 (Zenodo 15065504)",
            locus_gene=r["marker"],
            sample_id="right_ovary_site_" + r["region"][-1],
        )
        for mine, theirs in zip(
            ("alt", "depth", "major", "minor", "purity"),
            ("alt_reads", "total_reads", "major_cn", "minor_cn", "caller_purity"),
        ):
            check(float(a[theirs]) == float(r[mine]), "selected count or assumption")
        w = wilson(int(r["alt"]), int(r["depth"]))
        check(
            all(abs(w[i] - float(a[k])) < 0.000051 for i, k in [(0, "wilson_95ci_lo"), (2, "wilson_95ci_hi")]),
            "published marginal bands",
        )
    benchmark = tables["amplicon_audit_benchmark"]
    groups = defaultdict(list)
    for r in benchmark:
        groups[r["project"], r["sample"], r["amplicon"]].append(r)
    check((len(benchmark), len(groups), len({k[1] for k in groups})) == (107, 103, 24), "graph units")
    cyc, ec, other = [], [], []
    statuses = ["lixiviant_" + f + "_status" for f in ("150bp_wgs", "20kb_hifi", "50kb_ont", "100kb_ul_ont")]
    for key, rows in groups.items():
        for field in statuses + [
            "closed_cycles_in_graph",
            "graph_topology_class",
            "min_span_homologous_bp",
            "min_span_ectopic_monomer_bp",
        ]:
            check(len({r[field] for r in rows}) == 1, "repeated graph consistency")
        tagged = any(r["amplicon_classifier_call"] == "ecDNA" for r in rows)
        row = rows[0]
        if int(row["closed_cycles_in_graph"]) > 0:
            cyc.append(row)
            if tagged:
                ec.append(row)
        elif tagged:
            other.append(key)
    check(
        (len(cyc), len(ec)) == (34, 22) and len(other) == 1 and other[0][1:] == ("PC3HSR_mono", "amplicon7"),
        "ecDNA definition",
    )
    check(all(r[f] == "Aliased (ecDNA or HSR)" for f in statuses for r in ec), "22 four-span ties")
    short = [r for r in cyc if r[statuses[1]] == "Resolved by span"]
    check({(r["sample"], r["amplicon"]) for r in short} == {("HCC827", "amplicon2"), ("HCC827", "amplicon3")}, "short controls")
    spans = []
    for r in tables["resolution_curves_summary"]:
        if not r["span_bp"]:
            continue
        size = int(r["span_bp"])
        sub = ec if int(r["total_cyclic_amplicons"]) == 22 else cyc
        q = [sum(int(s[key]) <= size for s in sub) for key in ("min_span_homologous_bp", "min_span_ectopic_monomer_bp")]
        check(q == [int(r["resolved_homologous_mapped"]), int(r["resolved_ectopic_monomer"])], "span parity")
        spans.append((len(sub), size, *q))
    check(len(spans) == 14, "all reported span rows")
    write_csv(out, "graph_spans", "graphs bases separated_mapped separated_ectopic", spans)
    pairs = tables["longitudinal_purity_vs_cn_ties"]
    audit = []
    for row in pairs:
        if not row["analysis_id"].startswith("pccf_unanchored_"):
            continue
        key = row["analysis_id"].split("pccf_unanchored_")[1]
        alt = one(pairs, analysis_id="pccf_anchored_" + key)
        for f in ("dilution_pair", "copy_number_state", "member_loci", "observed_alt_over_dp"):
            check(row[f] == alt[f], "paired dilution evidence")
        check(row["dilution_pair"] == "50pct_to_20pct", "matching dilutions")
        vals = []
        for s in (row, alt):
            lo, hi = float(s["min_delta_ccf"]), float(s["max_delta_ccf"])
            check(lo <= 0 <= hi and s["allows_zero_change"] == "yes", "no-change control")
            check((lo <= -0.5 <= hi) == (s["allows_50pct_contraction"] == "yes"), "absolute threshold")
            vals.extend([lo, hi])
        audit.append([key, "pool" if key.endswith("_pool") else "single", *vals])
    singles = [a for a in audit if a[1] == "single"]
    pools = [a for a in audit if a[1] == "pool"]
    check(len(singles) == 8 and len(pools) == 2 and all(a[2] <= -0.5 for a in audit), "wide bands")
    check(sum(a[4] > -0.5 for a in singles) == 3 and sum(a[4] > -0.5 for a in pools) == 1, "anchored contrast")
    check(next(a[2:] for a in pools if a[0].startswith("CN20")) == [-0.8732, 0.5791, -0.2541, 0.2365], "CN20")
    check(next(a[2:] for a in pools if a[0].startswith("CN30")) == [-0.9098, 0.606, -0.6162, 0.3754], "CN30")
    check(
        one(pairs, analysis_id="pccf_anchored_CN20_LOH_4locus_pool")["observed_alt_over_dp"] == "48/116 -> 20/105",
        "pooled counts",
    )
    write_csv(out, "dilution_pairs", "unit type wide_low wide_high anchored_low anchored_high", audit)
    p20 = 2 * 0.2 / (3.05 * 0.8 + 2 * 0.2)
    for name, expected in (("ASCAT", 1.0), ("FACETS", 0.2779), ("PURPLE", 0.16)):
        r = one(tables["dilution_purity_ploidy_comparison"], dilution_label="20pct", caller=name)
        check(
            abs(float(r["expected_cellular_purity_psi305"]) - p20) < 0.0001 and float(r["estimated_purity"]) == expected,
            "20 percent purity comparison",
        )
    for dilution, other, flips in (("20pct", "ASCAT", 500), ("50pct", "ASCAT", 0), ("20pct", "FACETS", 0)):
        r = one(
            tables["pyclone_ccf_flips"],
            dilution_label=dilution,
            caller_a="PURPLE",
            caller_b=other,
            density_model="beta-binomial",
        )
        check(int(r["matched_snv_count"]) == 500 and int(r["clonal_090_flip_count"]) == flips, "conditional flip count")
    calls = tables["hgsoc_tool_concordance"]
    modes = defaultdict(dict)
    for r in calls:
        key = r["patient"], r["clone_pair"]
        mode = r["sequencing_mode"]
        check(key not in modes[mode], "clone pair uniqueness")
        labels = [r[f + "_call"].split(" (")[0] for f in ("conipher", "pairtree", "orchard", "phyclone")]
        split = len(set(labels)) > 1
        check(split == (r["tools_disagree"] == "yes"), "recount four labels")
        modes[mode][key] = split
        if key == ("p2", "C-E") and mode == "wgs_t":
            check(labels == ["linear_anc_desc", "parallel_branching", "parallel_branching", "linear_anc_desc"], "C-E")
    t, w = modes["wgs_t"], modes["wgs"]
    check(len(t) == len(w) == 24 and t.keys() == w.keys(), "same pairs")
    check(sum(t.values()) == sum(w.values()) == 14 and sum(t[k] and w[k] for k in t) == 13, "overlap")
    check(
        {k for k in t if t[k] and not w[k]} == {("p3", "B-F")}
        and {k for k in w if w[k] and not t[k]} == {("p9", "A-C")},
        "discordance identities",
    )
    write_csv(out, "paired_modes", "cohort_code clone_pair split_wgs_t split_wgs", [[*k, int(t[k]), int(w[k])] for k in sorted(t)])
    c = tables["phylo_tumor_clones_summary"]
    a = one(c, case_id="p2_esrrg_glis3_mult12")
    b = one(c, case_id="p2_esrrg_glis3_fixed_m1")
    check(
        a["accessible_relations"] == "linear_x_to_y; parallel_branching"
        and b["accessible_relations"] == "linear_x_to_y"
        and "GLIS3 mut_mult=2" in b["input_premise"],
        "model sensitivity",
    )
    check(one(c, case_id="p2_posctrl_B_vs_C")["accessible_relations"] == "parallel_branching", "branch control")
    s = tables["variant_tumor_cna_summary"]
    for k, phrases in [
        ("paired_ccf_p2_esrrg_changeset", ["[-0.7063, -0.5226]", "[-0.4126, -0.0844]", "[+0.0519, +0.2694]"]),
        ("paired_ccf_p2_esrrg_stationary", ["[-0.4126, -0.0844]"]),
        ("paired_ccf_p2_glis3_m123_all9", ["[-0.9748, -0.0837]"]),
    ]:
        check(all(q in one(s, case_id=k)["interval_or_verdict_summary"] for q in phrases), "published components")
    designs = tables["variant_assay_design_summary"]
    check(
        [
            one(designs, case_id=k)["minimum_relative_cost"]
            for k in ("assay_bulk_only_unresolvable", "assay_full_menu_optimal", "assay_post_baf_scdna_only")
        ]
        == ["infeasible", "5", "2"],
        "menu units",
    )
    print("Ten pinned source tables matched. Graph, dilution, multi-region, and menu summaries checked.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, help="Root of the case-studies checkout at the revision in sources.json")
    parser.add_argument("--out", type=Path, default=HERE / "recomputed")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    check_dosage(args.out)
    counts = check_cases(args.out)
    if args.repo:
        check_public(args.repo, counts, args.out)
    else:
        print("Public source comparison skipped. Pass --repo to check the ten source files.")
