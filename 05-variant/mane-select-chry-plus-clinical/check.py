"""Check the published tables offline. Optionally test complete candidate files after replay.py."""

import argparse
import csv
import tempfile
from pathlib import Path
from collections import Counter
from compare_select import parse, reference, diff, SUMMARY, FIELDS

ROOT = Path(__file__).resolve().parent


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def csv_rows(name):
    with (ROOT / "tables" / (name + ".csv")).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def check_tables():
    p = csv_rows("pairs")
    seven = csv_rows("seven")
    blocks = csv_rows("blocks")
    subs = csv_rows("substitutions")
    mem = csv_rows("membership")
    policies = csv_rows("policies")
    exc = csv_rows("exclusions")
    check(
        Counter(x["reason"] for x in exc) == {"off_list": 64, "no_CDS": 70, "nontriplet": 1}, "Exclusions"
    )
    check(len({x["RefSeq_nuc"] for x in exc}) == 135 and 19437 - 74 - len(exc) == 19228, "Denominator")
    check(
        [(x["symbol"], x["CDS_bp"]) for x in exc if x["reason"] == "nontriplet"] == [("TMEM247", "659")],
        "Exception",
    )
    check(
        [(int(x["transcripts"]), int(x["distinct_gene_ids"])) for x in policies]
        == [(19228, 19228), (19185, 19185), (19302, 19228), (19259, 19185)],
        "Policy matrix",
    )
    check(Counter(x["change"] for x in mem) == {"added": 74, "removed": 43}, "Membership totals")
    check(
        len({x["RefSeq_nuc"] for x in mem}) == len({x["Ensembl_nuc"] for x in mem}) == 117, "Transcript IDs"
    )
    check(
        all(
            (x["change"] == "removed") == (x["chrom"] == "chrY") == (x["MANE_status"] == "MANE Select")
            for x in mem
        ),
        "Membership directions",
    )
    check(Counter(x["keep"] for x in p) == {"first": 28, "last": 46}, "Shortcut sizes")
    check([{k: x[k] for k in subs[0]} for x in p] == subs, "Substitution table")
    check(
        {(x["plus_refseq"], x["plus_enst"]) for x in p}
        == {(x["RefSeq_nuc"], x["Ensembl_nuc"]) for x in mem if x["change"] == "added"},
        "All Plus keys",
    )
    both = [{x["gene_id"] for x in p if x["keep"] == k} for k in ("first", "last")]
    check(both[0] & both[1] == {"GeneID:2778"} and len(both[0] | both[1]) == 73, "GNAS")
    for x in p:
        for side in ("select", "plus"):
            check(
                int(x[side + "_CDS_bp"]) == int(x["shared_CDS_bp"]) + int(x[side + "_only_bp"]),
                "CDS arithmetic",
            )
        check(
            (x["same_span"] == "True")
            == ((x["select_start"], x["select_end"]) == (x["plus_start"], x["plus_end"])),
            "Outer coordinates",
        )
    check(
        Counter(x["keep"] for x in p if x["same_span"] == "True") == {"first": 13, "last": 23},
        "Matching spans",
    )
    check(
        {x["symbol"] for x in p if x["plus_only_bp"] == "0"} == {"NF1", "GATA2"},
        "No Plus-specific positions",
    )
    check([x["symbol"] for x in p if x["same_protein"] == "True"] == ["GATA2"], "Same protein")
    check(
        Counter(
            (
                int(x["gff_select_only_bp"]) - int(x["select_only_bp"]),
                int(x["gff_plus_only_bp"]) - int(x["plus_only_bp"]),
            )
            for x in p
        )
        == {(0, 0): 53, (3, 3): 21},
        "Format differences",
    )
    kras = next(x for x in p if x["symbol"] == "KRAS")
    check(
        [kras[k] for k in ("select_only_bp", "plus_only_bp", "gff_select_only_bp", "gff_plus_only_bp")]
        == ["114", "117", "117", "120"],
        "KRAS",
    )
    check(
        seven == sorted((x for x in p if x["same_length_profile"] == "True"), key=lambda x: x["symbol"]),
        "Subset",
    )
    check(
        {x["symbol"]: int(x["aa_mismatches_if_equal_length"]) for x in seven}
        == dict(CACNA1C=22, DNM1=15, GRIA3=9, NEB=28, SCN2A=1, SCN8A=2, SLC39A14=20),
        "Protein-position table",
    )
    check(Counter(x["keep"] for x in seven) == {"first": 3, "last": 4}, "Seven by shortcut")
    for x in seven:
        for kind in ("exon", "CDS"):

            def read(side):
                sel = [z for z in blocks if z["refseq"] == x[side + "_refseq"] and z["feature"] == kind]
                iv = [(int(z["start_1based"]), int(z["end_inclusive"])) for z in sel]
                check(iv == sorted(iv, reverse=x["strand"] == "-") and bool(iv), "Order")
                check([int(z["ordinal_5to3"]) for z in sel] == list(range(1, len(iv) + 1)), "Ordinals")
                check([int(z["length_bp"]) for z in sel] == [b - a + 1 for a, b in iv], "Closed lengths")
                return iv

            a, b = read("select"), read("plus")
            check(
                a != b and [j - i + 1 for i, j in a] == [j - i + 1 for i, j in b],
                "Length profiles and coordinates",
            )
            check(min(a)[0] == min(b)[0] and max(a)[1] == max(b)[1], "Outermost bases")
            if kind == "CDS":
                for src, other, side in ((a, b, "select"), (b, a, "plus")):
                    unique = sorted(set(src) - set(other))
                    check(
                        "|".join(f"{i}-{j}" for i, j in unique) == x[side + "_only_intervals"],
                        "Changed blocks",
                    )
                    check(
                        sum(j - i + 1 for i, j in unique) == int(x[side + "_only_bp"]), "Directional counts"
                    )
    print("Offline table checks passed. Source verification is a separate replay.")


def check_demos():
    gold = reference(ROOT / "cache" / SUMMARY)
    genes = reference(ROOT / "cache" / SUMMARY, "hg002")
    for name, count in [("select", 0), ("first", 28), ("last", 46), ("constructed_seven", 7), ("hg002", 0)]:
        sample = parse(ROOT / "build" / "demo" / (name + ".tsv"))
        check(len(diff(genes if name == "hg002" else gold, sample)) == count, "Candidate " + name)
    check(len(diff(gold, genes)) == len(diff(genes, gold)) == 135, "Wrong policy")
    print(
        "Full manifest tests passed. Differences for Select, first, last, constructed and HG002 were 0, 28, 46, 7 and 0."
    )


def check_parser():
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "x.tsv"
        line = "GeneID:6334\tNM_001330260.2\tENST00000627620.5\n"
        header = "\t".join(FIELDS) + "\n"
        path.write_text(header + line, encoding="utf-8")
        good = parse(path)
        check(not diff(good, good), "Self match")
        for value in [
            header,
            header + line + line,
            header + line.replace(".2\t", "\t"),
            header + line.replace(".5\n", "\n"),
            line,
            header + line.strip() + "\tbad\n",
        ]:
            path.write_text(value, encoding="utf-8")
            try:
                parse(path)
            except ValueError:
                continue
            raise ValueError("Malformed input accepted")
        check(
            [r[0] for r in diff(good, {"GeneID:6334": ("NM_001330260.2", "ENST00000627620.6")})]
            == ["different_accession_pair"],
            "ENST version",
        )
        check(
            [r[0] for r in diff(good, {"GeneID:6334": ("NM_001330260.3", "ENST00000627620.5")})]
            == ["different_accession_pair"],
            "NM version",
        )
        check(len(diff(good, {"GeneID:9999": next(iter(good.values()))})) == 2, "Both directions")
    print("Candidate parser and negative controls passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--demos", action="store_true")
    args = parser.parse_args()
    check_tables()
    check_parser()
    if args.demos:
        check_demos()
