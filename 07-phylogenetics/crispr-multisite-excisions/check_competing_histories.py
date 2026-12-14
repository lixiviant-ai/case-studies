#!/usr/bin/env python3
"""Zero-dependency verifier for the KP-Tracer 3505_Lkb1_T3 multisite Cas9 excision illusion.

Runs with Python 3 standard library only (no third-party packages required).
Reads the verbatim 4-cell x 2-cassette table extracted from Yang et al. (Cell, 2022;
GSE191015 / Zenodo 5847462, CC BY 4.0) in `results/telling_subclone_example.csv` and verifies:

1. Physical Cas9 cassette simulation (one spanning r1-r3 deletion = one physical event;
   a late spanning excision overwrites any earlier scar at interior target r2):
   - History A: ((c1, c3), (c2, c4))  ->  12 physical Cas9 events, 24/24 raw target strings exact
   - History B: ((c1, c2), (c3, c4))  ->  12 physical Cas9 events, 24/24 raw target strings exact
   Both opposing lineage topologies reproduce 100% of observed raw r1/r2/r3 CIGAR strings
   with the exact same physical event count (12 vs. 12).

2. Flattened 6-column independent-site star-homoplasy parsimony (treating r1, r2, r3
   as separate columns, as in standard Cassiopeia / Startle input matrices):
   - ((c1, c2), (c3, c4))  ->  14 column-level edits  (wins by 3 edits!)
   - ((c1, c3), (c2, c4))  ->  17 column-level edits
   - ((c1, c4), (c2, c3))  ->  18 column-level edits
   Triple-counting the single 108-bp spanning deletion `CCGAA[113:108D]CGGAG` across
   r1, r2, and r3 manufactures a 3-edit margin locking `{c1, c2}` even though physical
   excision mechanics yield an exact tie.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

ROOT_INTACT = {
    "GCCTTCAATTCCAA": ("INTACT_r1", "INTACT_r2", "ATTCG[None]CGGAG"),
    "TTTCGTCGCTCTTC": ("INTACT_r1", "INTACT_r2", "ATTCG[None]CGGAG"),
}

CASSETTES = ("GCCTTCAATTCCAA", "TTTCGTCGCTCTTC")
CELLS = ("c1", "c2", "c3", "c4")


def load_observed(csv_path: Path) -> dict[str, dict[str, tuple[str, str, str]]]:
    obs: dict[str, dict[str, tuple[str, str, str]]] = {c: {} for c in CELLS}
    with open(csv_path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            obs[row["cell_label"]][row["intBC"]] = (row["r1"], row["r2"], row["r3"])
    for c in CELLS:
        for ib in CASSETTES:
            assert ib in obs[c], f"Missing {c} / {ib} in {csv_path}"
    return obs


def apply_events(
    state: dict[str, list[str]],
    events: list[tuple[str, tuple[int, ...], str]],
) -> dict[str, list[str]]:
    """Apply irreversible physical Cas9 edits or spanning excisions on a cassette.

    Each event is `(intBC, affected_slots, cigar_string)`:
    - Single-site edit: `affected_slots` has length 1 (e.g. `(1,)` for r2); requires target intact.
    - Spanning excision: `affected_slots` is contiguous `(0, 1, 2)` (r1-r3); requires outer
      breakpoint sites not already excised and overwrites any earlier interior scar in one event.
    """
    nxt = {ib: list(vals) for ib, vals in state.items()}
    for ib, slots, cigar in events:
        if len(slots) == 1:
            s = slots[0]
            assert nxt[ib][s].startswith("INTACT") or "[None]" in nxt[ib][s], (
                f"Single-site edit on already-scarred slot {ib}:r{s+1} = {nxt[ib][s]}"
            )
            nxt[ib][s] = cigar
        else:
            # Physical spanning deletion across contiguous slots overwrites interior target(s)
            assert slots == tuple(range(min(slots), max(slots) + 1)), f"Non-contiguous excision {slots}"
            for s in slots:
                nxt[ib][s] = cigar
    return nxt


def simulate_history(
    topology_name: str,
    branch_events: dict[str, list[tuple[str, tuple[int, ...], str]]],
    tree_paths: dict[str, tuple[str, ...]],
    observed: dict[str, dict[str, tuple[str, str, str]]],
) -> int:
    total_events = sum(len(evs) for evs in branch_events.values())
    for cell in CELLS:
        state = {ib: list(vals) for ib, vals in ROOT_INTACT.items()}
        for branch in tree_paths[cell]:
            state = apply_events(state, branch_events[branch])
        for ib in CASSETTES:
            got = tuple(state[ib])
            exp = observed[cell][ib]
            assert got == exp, (
                f"{topology_name} mismatch on {cell} / {ib}:\n  simulated={got}\n  observed ={exp}"
            )
    return total_events


def star_homoplasy_column_score(
    col_states: dict[str, int],
    clades: tuple[tuple[str, str], tuple[str, str]],
) -> int:
    """Exact unweighted star-homoplasy small parsimony score for one column on a rooted
    4-leaf balanced tree `((a,b),(c,d))`.

    Under irreversible star homoplasy (root = 0, transitions only 0 -> s > 0, no s1 -> s2):
    - A state s > 0 can be gained once at the root iff ALL 4 leaves carry s (cost 1).
    - Otherwise, within each sister pair (u, v), if both carry s > 0 it is gained once
      on their parent branch (cost 1); if only one carries s > 0 it is gained on its leaf (cost 1).
    """
    vals = [col_states[c] for c in CELLS]
    if vals[0] > 0 and all(v == vals[0] for v in vals):
        return 1
    cost = 0
    for u, v in clades:
        su, sv = col_states[u], col_states[v]
        if su > 0 and su == sv:
            cost += 1
        else:
            if su > 0:
                cost += 1
            if sv > 0:
                cost += 1
    return cost


def main() -> int:
    here = Path(__file__).resolve().parent
    csv_path = here / "results" / "telling_subclone_example.csv"
    observed = load_observed(csv_path)

    # Shorthand CIGAR strings directly from KPTracer.alleleTable.FINAL.txt (3505_Lkb1_T3)
    A = "GCCTTCAATTCCAA"
    B = "TTTCGTCGCTCTTC"
    EXC_108D = "CCGAA[113:108D]CGGAG"
    A_R2_2D = "TAACG[163:2D]ATCTC"
    B_R2_7D = "CGATA[166:7D]TTCAT"
    B_R3_3D = "AATTC[220:3D]GAGGA"

    # ------------------------------------------------------------------
    # History A: ((c1, c3), (c2, c4))
    # Ancestral scar A:r2=2D gained at root; shared scar B:r3=3D unites {c1, c3};
    # late 108-bp r1-r3 excision on A occurs on c1 and c2 branches, erasing A:r2=2D.
    # Total physical Cas9 events = 12.
    # ------------------------------------------------------------------
    history_a_events = {
        "root": [
            (B, (1,), B_R2_7D),                 # 1. early shared scar B:r2
            (A, (1,), A_R2_2D),                 # 2. early scar A:r2 (later overwritten in c1 & c2!)
        ],
        "c1c3": [
            (B, (2,), B_R3_3D),                 # 3. single shared gain of B:r3 uniting {c1, c3}
        ],
        "c2c4": [],
        "c1": [
            (A, (0, 1, 2), EXC_108D),           # 4. late 108-bp r1-r3 excision (erases A:r2=2D!)
            (B, (0,), "ACGCC[110:12D]GACAA"),   # 5. private B:r1
        ],
        "c2": [
            (A, (0, 1, 2), EXC_108D),           # 6. late 108-bp r1-r3 excision (erases A:r2=2D!)
            (B, (0,), "CGCCG[111:1I]AAAAAA"),   # 7. private B:r1
        ],
        "c3": [
            (A, (0,), "CGCCG[111:2I]AAAAAAA"),  # 8. private A:r1
            (A, (2,), "TAATT[219:2D]CGGAG"),    # 9. private A:r3
            (B, (0,), "GCCGA[112:2I]ACAAAAT"),  # 10. private B:r1
        ],
        "c4": [
            (A, (0,), "CGCCG[111:1I]AAAAAA"),   # 11. private A:r1
            (B, (0,), "CGCCG[111:1D]AAAAT"),    # 12. private B:r1
        ],
    }
    history_a_paths = {
        "c1": ("root", "c1c3", "c1"),
        "c3": ("root", "c1c3", "c3"),
        "c2": ("root", "c2c4", "c2"),
        "c4": ("root", "c2c4", "c4"),
    }

    # ------------------------------------------------------------------
    # History B: ((c1, c2), (c3, c4))
    # Early shared 108-bp excision unites {c1, c2}; early A:r2=2D unites {c3, c4};
    # B:r3=3D gained independently on c1 and c3.
    # Total physical Cas9 events = 12.
    # ------------------------------------------------------------------
    history_b_events = {
        "root": [
            (B, (1,), B_R2_7D),                 # 1. early shared scar B:r2
        ],
        "c1c2": [
            (A, (0, 1, 2), EXC_108D),           # 2. single shared 108-bp r1-r3 excision uniting {c1, c2}
        ],
        "c3c4": [
            (A, (1,), A_R2_2D),                 # 3. single shared scar A:r2 uniting {c3, c4}
        ],
        "c1": [
            (B, (0,), "ACGCC[110:12D]GACAA"),   # 4. private B:r1
            (B, (2,), B_R3_3D),                 # 5. independent gain of B:r3
        ],
        "c2": [
            (B, (0,), "CGCCG[111:1I]AAAAAA"),   # 6. private B:r1
        ],
        "c3": [
            (A, (0,), "CGCCG[111:2I]AAAAAAA"),  # 7. private A:r1
            (A, (2,), "TAATT[219:2D]CGGAG"),    # 8. private A:r3
            (B, (0,), "GCCGA[112:2I]ACAAAAT"),  # 9. private B:r1
            (B, (2,), B_R3_3D),                 # 10. independent gain of B:r3
        ],
        "c4": [
            (A, (0,), "CGCCG[111:1I]AAAAAA"),   # 11. private A:r1
            (B, (0,), "CGCCG[111:1D]AAAAT"),    # 12. private B:r1
        ],
    }
    history_b_paths = {
        "c1": ("root", "c1c2", "c1"),
        "c2": ("root", "c1c2", "c2"),
        "c3": ("root", "c3c4", "c3"),
        "c4": ("root", "c3c4", "c4"),
    }

    cost_a = simulate_history("History A ((c1,c3),(c2,c4))", history_a_events, history_a_paths, observed)
    cost_b = simulate_history("History B ((c1,c2),(c3,c4))", history_b_events, history_b_paths, observed)
    assert cost_a == 12 and cost_b == 12, f"Expected exact 12 vs 12 tie, got {cost_a} vs {cost_b}"

    # ------------------------------------------------------------------
    # Flattened 6-column independent-site star-homoplasy encoding
    # (exact encoding used by KP-Tracer character matrices / Cassiopeia / Startle)
    # ------------------------------------------------------------------
    flat_cols: list[tuple[str, dict[str, int]]] = []
    for ib, prefix in ((A, "A"), (B, "B")):
        for slot in range(3):
            token_to_int: dict[str, int] = {}
            col_map: dict[str, int] = {}
            nxt_id = 1
            for cell in CELLS:
                tok = observed[cell][ib][slot]
                if "[None]" in tok:
                    col_map[cell] = 0
                else:
                    if tok not in token_to_int:
                        token_to_int[tok] = nxt_id
                        nxt_id += 1
                    col_map[cell] = token_to_int[tok]
            flat_cols.append((f"{prefix}_r{slot+1}", col_map))

    topologies = [
        ("History B: ((c1,c2),(c3,c4))", (("c1", "c2"), ("c3", "c4"))),
        ("History A: ((c1,c3),(c2,c4))", (("c1", "c3"), ("c2", "c4"))),
        ("History C: ((c1,c4),(c2,c3))", (("c1", "c4"), ("c2", "c3"))),
    ]
    flat_scores = {}
    for name, clades in topologies:
        per_col = [star_homoplasy_column_score(col_map, clades) for _, col_map in flat_cols]
        flat_scores[name] = (sum(per_col), per_col)

    assert flat_scores["History B: ((c1,c2),(c3,c4))"][0] == 14
    assert flat_scores["History A: ((c1,c3),(c2,c4))"][0] == 17
    assert flat_scores["History C: ((c1,c4),(c2,c3))"][0] == 18

    print("=" * 78)
    print("VERIFIED: KP-Tracer 3505_Lkb1_T3 4-Cell x 2-Cassette Excision-Overwrite Tie")
    print("=" * 78)
    print(f"Input table: {csv_path.name} (24/24 raw r1/r2/r3 CIGAR strings verified byte-identical)")
    print()
    print("1. PHYSICAL CASSETTE MECHANICS (1 spanning r1-r3 deletion = 1 event; erases r2):")
    print(f"   History A  ((c1,c3),(c2,c4))  [late 108-bp excision erases r2=2D] : {cost_a} physical Cas9 events  [EXACT MATCH]")
    print(f"   History B  ((c1,c2),(c3,c4))  [early shared 108-bp excision]      : {cost_b} physical Cas9 events  [EXACT MATCH]")
    print("   --> Exact 12 vs. 12 physical tie: neither {c1,c2} nor {c1,c3} is uniquely determined.")
    print()
    print("2. FLATTENED 6-COLUMN INDEPENDENT-SITE PARSIMONY (Cassiopeia / Startle encoding):")
    col_hdr = "  ".join(f"{name:>4s}" for name, _ in flat_cols)
    print(f"   Topology                       Total   Per-column ({col_hdr})")
    for name, (tot, per_col) in flat_scores.items():
        vals = "  ".join(f"{v:4d}" for v in per_col)
        print(f"   {name:30s} {tot:5d}   ({vals})")
    print("   --> Triple-counting the 108-bp r1-r3 deletion across A_r1, A_r2, A_r3 fabricates")
    print("       a 3-edit margin (14 vs. 17) locking {c1, c2} on identical raw sequences.")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
