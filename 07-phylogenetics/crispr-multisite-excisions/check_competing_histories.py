#!/usr/bin/env python3
"""Zero-dependency verifier for the KP-Tracer 3505_Lkb1_T3 multisite Cas9 excision illusion.

Runs with Python 3 standard library only (no third-party packages or Lixiviant account required).
Reads the verbatim 4-cell x 2-cassette table extracted from Yang et al. (Cell, 2022;
GSE191015 / Zenodo 5847462, CC BY 4.0) in `telling_subclone_example.csv` and verifies:

1. Physical Cas9 cassette simulation (one spanning r1-r3 deletion = one physical event;
   a late spanning excision overwrites any earlier scar at interior target r2):
   - History A: ((c1, c3), (c2, c4))  ->  12 physical Cas9 events, 24/24 raw target strings exact
   - History B: ((c1, c2), (c3, c4))  ->  12 physical Cas9 events, 24/24 raw target strings exact
   Both opposing lineage topologies reproduce 100% of observed raw r1/r2/r3 CIGAR strings
   with the exact same physical event count (12 vs. 12).

2. Flattened 6-column independent-site star-homoplasy parsimony (treating r1, r2, r3
   as separate columns, as in Cassiopeia 3.0.0 and Startle v1.1.0+ input matrices):
   - ((c1, c2), (c3, c4))  ->  14 column-level edits  (wins by 3 edits!)
   - ((c1, c3), (c2, c4))  ->  17 column-level edits
   - ((c1, c4), (c2, c3))  ->  18 column-level edits
   Triple-counting the single 108-bp spanning deletion `CCGAA[113:108D]CGGAG` across
   r1, r2, and r3 manufactures a 3-edit margin locking `{c1, c2}` even though physical
   excision mechanics yield an exact tie.

3. Single-event excision-collapsed 6-column star-homoplasy parsimony (keeping the
   108-bp r1-r3 deletion once at A_r1 and masking duplicate copies at A_r2 and A_r3
   as missing `-1`):
   - ((c1, c2), (c3, c4))  ->  12 edits
   - ((c1, c3), (c2, c4))  ->  12 edits  (exact tie restored!)
   - ((c1, c4), (c2, c3))  ->  13 edits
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


def find_input_csv(here: Path) -> Path:
    for cand in (here / "results" / "telling_subclone_example.csv", here / "telling_subclone_example.csv"):
        if cand.exists():
            return cand
    raise FileNotFoundError(f"Could not find telling_subclone_example.csv near {here}")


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
    """Apply irreversible physical Cas9 edits or spanning excisions on a cassette."""
    nxt = {ib: list(vals) for ib, vals in state.items()}
    for ib, slots, cigar in events:
        if len(slots) == 1:
            s = slots[0]
            assert nxt[ib][s].startswith("INTACT") or "[None]" in nxt[ib][s], (
                f"Single-site edit on already-scarred slot {ib}:r{s+1} = {nxt[ib][s]}"
            )
            nxt[ib][s] = cigar
        else:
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
    4-leaf balanced tree `((a,b),(c,d))`, supporting missing entries (`-1`).

    Under irreversible star homoplasy (root = 0, transitions only 0 -> s > 0, no s1 -> s2;
    missing `-1` can match any ancestral state at zero cost):
    - Dynamic programming over internal node assignments {0} union observed positive states.
    """
    pos_states = sorted({v for v in col_states.values() if v > 0})
    if not pos_states:
        return 0
    cand_states = [0] + pos_states

    def leaf_cost(obs: int, parent_state: int) -> int:
        if obs == -1:
            return 0
        if obs == parent_state:
            return 0
        if parent_state == 0 and obs > 0:
            return 1
        return 10**9  # irreversible: cannot revert s -> 0 or change s1 -> s2

    best_total = 10**9
    for r_st in cand_states:
        root_gain = 1 if r_st > 0 else 0
        sub_cost = 0
        for u, v in clades:
            best_clade = 10**9
            for c_st in cand_states:
                if r_st > 0 and c_st != r_st:
                    continue
                edge_gain = 1 if (r_st == 0 and c_st > 0) else 0
                c_cost = edge_gain + leaf_cost(col_states[u], c_st) + leaf_cost(col_states[v], c_st)
                if c_cost < best_clade:
                    best_clade = c_cost
            sub_cost += best_clade
        if root_gain + sub_cost < best_total:
            best_total = root_gain + sub_cost
    return best_total


def main() -> int:
    here = Path(__file__).resolve().parent
    csv_path = find_input_csv(here)
    observed = load_observed(csv_path)

    A = "GCCTTCAATTCCAA"
    B = "TTTCGTCGCTCTTC"
    EXC_108D = "CCGAA[113:108D]CGGAG"
    A_R2_2D = "TAACG[163:2D]ATCTC"
    B_R2_7D = "CGATA[166:7D]TTCAT"
    B_R3_3D = "AATTC[220:3D]GAGGA"

    history_a_events = {
        "root": [
            (B, (1,), B_R2_7D),
            (A, (1,), A_R2_2D),
        ],
        "c1c3": [(B, (2,), B_R3_3D)],
        "c2c4": [],
        "c1": [
            (A, (0, 1, 2), EXC_108D),
            (B, (0,), "ACGCC[110:12D]GACAA"),
        ],
        "c2": [
            (A, (0, 1, 2), EXC_108D),
            (B, (0,), "CGCCG[111:1I]AAAAAA"),
        ],
        "c3": [
            (A, (0,), "CGCCG[111:2I]AAAAAAA"),
            (A, (2,), "TAATT[219:2D]CGGAG"),
            (B, (0,), "GCCGA[112:2I]ACAAAAT"),
        ],
        "c4": [
            (A, (0,), "CGCCG[111:1I]AAAAAA"),
            (B, (0,), "CGCCG[111:1D]AAAAT"),
        ],
    }
    history_a_paths = {
        "c1": ("root", "c1c3", "c1"),
        "c3": ("root", "c1c3", "c3"),
        "c2": ("root", "c2c4", "c2"),
        "c4": ("root", "c2c4", "c4"),
    }

    history_b_events = {
        "root": [(B, (1,), B_R2_7D)],
        "c1c2": [(A, (0, 1, 2), EXC_108D)],
        "c3c4": [(A, (1,), A_R2_2D)],
        "c1": [
            (B, (0,), "ACGCC[110:12D]GACAA"),
            (B, (2,), B_R3_3D),
        ],
        "c2": [(B, (0,), "CGCCG[111:1I]AAAAAA")],
        "c3": [
            (A, (0,), "CGCCG[111:2I]AAAAAAA"),
            (A, (2,), "TAATT[219:2D]CGGAG"),
            (B, (0,), "GCCGA[112:2I]ACAAAAT"),
            (B, (2,), B_R3_3D),
        ],
        "c4": [
            (A, (0,), "CGCCG[111:1I]AAAAAA"),
            (B, (0,), "CGCCG[111:1D]AAAAT"),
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

    # Build flattened (3C) and single-event excision-collapsed (masking duplicate adjacent slots as -1) encodings
    flat_cols: list[tuple[str, dict[str, int]]] = []
    coll_cols: list[tuple[str, dict[str, int]]] = []
    for ib, prefix in ((A, "A"), (B, "B")):
        for slot in range(3):
            token_to_int: dict[str, int] = {}
            f_map: dict[str, int] = {}
            c_map: dict[str, int] = {}
            nxt_id = 1
            for cell in CELLS:
                r1, r2, r3 = observed[cell][ib]
                tok = (r1, r2, r3)[slot]
                if "[None]" in tok:
                    st = 0
                else:
                    if tok not in token_to_int:
                        token_to_int[tok] = nxt_id
                        nxt_id += 1
                    st = token_to_int[tok]
                f_map[cell] = st
                # Mask duplicate adjacent copies of a physical spanning deletion as -1
                is_dup = (
                    (slot in (1, 2) and ("[None]" not in r1) and r1 == r2 == r3)
                    or (slot == 1 and ("[None]" not in r1) and r1 == r2)
                    or (slot == 2 and ("[None]" not in r2) and r2 == r3)
                )
                c_map[cell] = -1 if is_dup else st
            flat_cols.append((f"{prefix}_r{slot+1}", f_map))
            coll_cols.append((f"{prefix}_r{slot+1}", c_map))

    topologies = [
        ("History B: ((c1,c2),(c3,c4))", (("c1", "c2"), ("c3", "c4"))),
        ("History A: ((c1,c3),(c2,c4))", (("c1", "c3"), ("c2", "c4"))),
        ("History C: ((c1,c4),(c2,c3))", (("c1", "c4"), ("c2", "c3"))),
    ]
    flat_scores = {
        name: (
            sum(star_homoplasy_column_score(cm, clades) for _, cm in flat_cols),
            [star_homoplasy_column_score(cm, clades) for _, cm in flat_cols],
        )
        for name, clades in topologies
    }
    coll_scores = {
        name: (
            sum(star_homoplasy_column_score(cm, clades) for _, cm in coll_cols),
            [star_homoplasy_column_score(cm, clades) for _, cm in coll_cols],
        )
        for name, clades in topologies
    }

    assert flat_scores["History B: ((c1,c2),(c3,c4))"][0] == 14
    assert flat_scores["History A: ((c1,c3),(c2,c4))"][0] == 17
    assert flat_scores["History C: ((c1,c4),(c2,c3))"][0] == 18

    assert coll_scores["History B: ((c1,c2),(c3,c4))"][0] == 12
    assert coll_scores["History A: ((c1,c3),(c2,c4))"][0] == 12
    assert coll_scores["History C: ((c1,c4),(c2,c3))"][0] == 13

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
    col_hdr = "  ".join(f"{name:>4s}" for name, _ in flat_cols)
    print("2. FLATTENED 6-COLUMN INDEPENDENT-SITE PARSIMONY (Cassiopeia / Startle encoding):")
    print(f"   Topology                       Total   Per-column ({col_hdr})")
    for name, (tot, per_col) in flat_scores.items():
        vals = "  ".join(f"{v:4d}" for v in per_col)
        print(f"   {name:30s} {tot:5d}   ({vals})")
    print("   --> Triple-counting the 108-bp r1-r3 deletion across A_r1, A_r2, A_r3 fabricates")
    print("       a 3-edit margin (14 vs. 17) locking {c1, c2} on identical raw sequences.")
    print()
    print("3. SINGLE-EVENT EXCISION-COLLAPSED PARSIMONY (duplicate A_r2, A_r3 masked as -1):")
    for name, (tot, per_col) in coll_scores.items():
        vals = "  ".join(f"{v:4d}" for v in per_col)
        print(f"   {name:30s} {tot:5d}   ({vals})")
    print("   --> Exact 12 vs. 12 tie restored independently under star-homoplasy parsimony.")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
