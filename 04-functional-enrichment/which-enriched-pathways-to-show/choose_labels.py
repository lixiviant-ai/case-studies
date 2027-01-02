"""Compare two figure panels locally. Python 3.10+, standard library.

Every input row is eligible. Supply one row per term and only its actual hit
IDs, separated by whitespace. No annotation lookup or statistical testing.
Use a new output folder. Import CSV identifiers into spreadsheets as text.
"""
import argparse
from collections import Counter
import csv
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
import json
from pathlib import Path
import re


@dataclass(frozen=True)
class Term:
    name: str
    bh: Decimal
    hits: frozenset[str]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_terms(path):
    terms = {}
    with path.open(newline="", encoding="utf-8-sig") as f:
        rows = csv.reader(f, strict=True)
        header = next(rows, [])
        keys = ("id", "name", "full_bh", "active_hits")
        require(set(keys) <= set(header) and len(header) == len(set(header)),
                "expected distinct headers including " + ", ".join(keys))
        for fields in rows:
            loc = f"CSV line {rows.line_num}: "
            require(len(fields) == len(header), loc + "wrong field count")
            row = dict(zip(header, fields))
            key, name, raw, genes = (row[k] for k in keys)
            require(key and not re.search(r"\s", key) and key not in terms,
                    loc + "empty, repeated or whitespace-containing pathway ID")
            require(name.strip(), loc + "empty name")
            require(re.fullmatch(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", raw),
                    loc + "expected a decimal full_bh value")
            bh = Decimal(raw)
            require(0 <= bh <= 1, loc + "full_bh outside [0,1]")
            hits = genes.split()
            require(hits and len(hits) == len(set(hits)), loc + "empty or repeated hit list entries")
            terms[key] = Term(name, bh, frozenset(hits))
    require(terms, "no data rows")
    return terms


def compare(terms, slots, pins):
    require(1 <= slots <= len(terms), "slots must be between 1 and the number of terms")
    require(len(pins) <= slots and len(set(pins)) == len(pins) and set(pins) <= terms.keys(),
            "pins must be distinct eligible IDs and fit within the slots")
    union = set().union(*(t.hits for t in terms.values()))
    free = slots - len(pins)
    order = sorted(terms.keys() - set(pins), key=lambda k: (terms[k].bh, k))
    ranked = list(pins) + order[:free]
    cut = None
    if 0 < free < len(order) and terms[order[free-1]].bh == terms[order[free]].bh:
        value = terms[order[free]].bh
        cut = {"full_bh": str(value),
               "taken": [k for k in order[:free] if terms[k].bh == value],
               "left_out": [k for k in order[free:] if terms[k].bh == value]}
    greedy = list(pins)
    remaining = union.difference(*(terms[k].hits for k in pins))
    while remaining and len(greedy) < slots:
        choice = min(terms.keys() - set(greedy),
                     key=lambda k: (-len(terms[k].hits & remaining), k))
        greedy.append(choice)
        remaining.difference_update(terms[choice].hits)

    info = {"eligible": len(terms), "universe_hits": len(union), "slots": slots,
            "pins": list(pins), "ranked_cutoff_tie": cut}
    steps, lookup = [], {}
    for method, panel in (("ranked", ranked), ("greedy", greedy)):
        counts = Counter(g for k in panel for g in terms[k].hits)
        info[method] = {"used": len(panel), "covered": len(counts),
                        "missed": len(union) - len(counts), "saturated": len(counts) == len(union)}
        lookup[method] = {}
        seen = set()
        for step, key in enumerate(panel, 1):
            term = terms[key]
            new = len(term.hits - seen)
            seen.update(term.hits)
            private = sum(counts[g] == 1 for g in term.hits)
            steps.append([method, step, int(key in pins), key, term.name, str(term.bh),
                          len(term.hits), new, len(seen), private])
            for g in term.hits:
                lookup[method].setdefault(g, []).append(key)
    genes = []
    for g in sorted(union):
        r, h = (lookup[m].get(g, []) for m in ("ranked", "greedy"))
        genes.append([g, int(bool(r)), int(bool(h)), " ".join(r), " ".join(h)])
    return info, steps, genes


def write_csv(path, header, rows):
    with path.open("x", newline="", encoding="utf-8") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run(path, slots, pins, out):
    info, steps, genes = compare(read_terms(path), slots, pins)
    out.mkdir(parents=True, exist_ok=False)
    write_csv(out / "panels.csv", "method step pinned id name full_bh hits new_hits cumulative unique_in_panel", steps)
    write_csv(out / "genes.csv", "gene ranked greedy ranked_ids greedy_ids", genes)
    text = json.dumps(info, indent=2, ensure_ascii=False)
    (out / "summary.json").write_text(text + "\n", encoding="utf-8", newline="\n")
    return text


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("csv", type=Path, help="CSV with id,name,full_bh,active_hits")
    parser.add_argument("--slots", type=int, default=10, help="maximum panel size (default 10)")
    parser.add_argument("--pin", action="append", default=[], metavar="ID",
                        help="include first in both panels, repeatable in order")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    args = parser.parse_args()
    try:
        print(run(args.csv, args.slots, args.pin, args.out))
        print("Greedy stops at full coverage. It is a heuristic, with no general optimality guarantee.")
    except (ValueError, InvalidOperation, OSError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
