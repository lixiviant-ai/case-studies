#!/usr/bin/env python3
"""Prepare exact public Lixiviant API request payloads for compound-heterozygote
MEC slack phasing audits and targeted confirmation panel design.

Documented public workflows:
  - sequence.phase-haplotypes.v1:
      https://lixiviant.ai/docs/modules/sequence/phase-haplotypes/
  - sequence.design-phasing-panel.v1:
      https://lixiviant.ai/docs/modules/sequence/design-phasing-panel/

Public API submission guide (quote -> approve -> submit via quickstart.py):
  https://lixiviant.ai/docs/quickstart/

Usage:
  python -B run_lixiviant_audit.py --locus KCNH2_illumina30x_pq100_cut --mode unit --slack 1 --out kcnh2_request.json
  python -B run_lixiviant_audit.py --locus NACA_illumina30x_switch_error --mode unit --slack 1 --dry-run
"""
import argparse
import csv
import json
import pathlib
import sys
from collections import defaultdict

DATA = pathlib.Path(__file__).resolve().parent / "data"


def list_loci() -> list:
    seen = []
    with (DATA / "hero_locus_fragments.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["locus_id"] not in seen:
                seen.append(r["locus_id"])
    return seen


def build_phase_request(locus_id: str, mode: str, slack: int) -> dict:
    sites_map = {}
    frags_map = defaultdict(list)
    with (DATA / "hero_locus_fragments.tsv").open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["locus_id"] != locus_id:
                continue
            sidx = int(r["site_index"])
            sid = f"s{sidx}_{r['site_pos']}"
            sites_map[sidx] = (sid, r["is_coding"] == "true")
            w = int(r["unit_weight"]) if mode == "unit" else int(r["phred_weight"])
            frags_map[(int(r["fragment_num"]), r["read_id"])].append([sid, int(r["allele"]), w])

    if not sites_map:
        sys.exit(f"Unknown locus_id '{locus_id}'. Available: {', '.join(list_loci())}")

    ordered_sids = [sites_map[i][0] for i in sorted(sites_map)]
    coding_sids = [sites_map[i][0] for i in sorted(sites_map) if sites_map[i][1]]
    pairs = [
        [coding_sids[i], coding_sids[j]]
        for i in range(len(coding_sids))
        for j in range(i + 1, len(coding_sids))
    ]
    fragments = [
        {"id": f"f{fnum}_{rid}", "observations": obs}
        for (fnum, rid), obs in sorted(frags_map.items())
    ]
    return {
        "source_id": f"{locus_id}_{mode}_slack{slack}",
        "sites": ordered_sids,
        "fragments": fragments,
        "pairs": pairs,
        "slack": slack,
        "spectrum": {"max_excess": 4 if locus_id.startswith("NACA") else (3 if mode == "unit" else 60)},
        "emit_variant_handoff": True,
    }


def main():
    ap = argparse.ArgumentParser(
        description="Build exact sequence.phase-haplotypes.v1 JSON request payloads from frozen sanitized fragment matrices."
    )
    ap.add_argument("--locus", default="KCNH2_illumina30x_pq100_cut", help="Hero or control locus_id from data/hero_locus_fragments.tsv")
    ap.add_argument("--mode", choices=("unit", "phred"), default="unit", help="Unit-read MEC (weight=1) or BAM Phred-weighted WMEC")
    ap.add_argument("--slack", type=int, default=1, help="Suboptimality slack budget (e.g., 0, 1, 2 for unit; 0, 30, 60 for Phred)")
    ap.add_argument("--out", help="Write JSON request payload to this path")
    ap.add_argument("--dry-run", action="store_true", help="Print JSON payload to stdout without writing a file")
    args = ap.parse_args()

    payload = build_phase_request(args.locus, args.mode, args.slack)
    text = json.dumps(payload, indent=2)

    if args.dry_run or not args.out:
        print(text)
        return

    out_path = pathlib.Path(args.out)
    out_path.write_text(text + "\n", encoding="utf-8")
    run_dir = out_path.stem + "-run"
    print(f"Wrote {out_path} ({len(payload['sites'])} sites, {len(payload['fragments'])} fragments, {len(payload['pairs'])} coding pairs).")
    print("Submit using the official Lixiviant quickstart client (https://lixiviant.ai/docs/quickstart/):")
    print(f"  export LIXIVIANT_API_KEY=\"$LIXIVIANT_API_KEY\"")
    print(f"  python3 quickstart.py quote {run_dir} --workflow sequence.phase-haplotypes.v1 --input request={out_path}")
    print(f"  python3 quickstart.py submit {run_dir} --approve \"$QUOTE_ID\"")


if __name__ == "__main__":
    main()
