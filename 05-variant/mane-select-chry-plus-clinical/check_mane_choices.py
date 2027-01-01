"""Audit MANE v1.5 transcript selection against the pinned release. Offline. Python 3.12+."""

import argparse
import csv
import gzip
import hashlib
from collections import Counter, defaultdict
from pathlib import Path

PIN = {
    "summary.txt": "d10ace2720681a3b2e0eefd9da4f551274a6b4141ac9bfd6a2565dfb6e9ad55c",
    "ensembl_genomic.gtf": "71d4b3c89c9d948683bf0db5d81b00d9ae9f3b943177b74cbd87e68f08e34d66",
    "refseq_protein.faa": "b12307f98481b6d8c4e17d9ecd1856ee1f64a63db6507ff7529f669e26f6f372",
    "ensembl_protein.faa": "49b71a5acb492cf692f990b584134528877f47b39d4539e1b9f05f607498b71a",
}
GENE = "#NCBI_GeneID"
SELECT = "MANE Select"
PLUS = "MANE Plus Clinical"


def require(value, label):
    if not value:
        raise ValueError(label)


def get_proteins(path, wanted):
    seqs = defaultdict(list)
    capture = False
    with gzip.open(path, "rt") as data:
        for line in data:
            if line.startswith(">"):
                name = line[1:].split()[0]
                capture = name in wanted
                if capture:
                    require(name not in seqs, f"Repeated FASTA record {name}")
            elif capture:
                seqs[name].append(line.strip())
    require(set(seqs) == wanted, "Missing FASTA record")
    return {k: "".join(v) for k, v in seqs.items()}


def audit(cache, dest, tie_dest):
    files = {}
    for k, pin in PIN.items():
        path = cache / f"MANE.GRCh38.v1.5.{k}.gz"
        require(hashlib.sha256(path.read_bytes()).hexdigest() == pin, f"Input differs: {path}")
        files[k] = path
    groups = defaultdict(list)
    with gzip.open(files["summary.txt"], "rt") as data:
        for row_number, row in enumerate(csv.DictReader(data, delimiter="\t"), 1):
            row["record"] = row_number
            groups[row[GENE]].append(row)
    require(Counter(map(len, groups.values())) == {1: 19290, 2: 72, 3: 1}, "MANE group counts")
    require(
        all(sum(x["MANE_status"] == SELECT for x in grp) == 1 for grp in groups.values()),
        "Select must be unique",
    )
    require([x["record"] for x in groups["GeneID:2778"]] == [1860, 1861, 1862], "GNAS data rows")
    print("GNAS data rows 1860-1862. Physical lines 1861-1863 including header.")
    select = [r for rows in groups.values() for r in rows if r["MANE_status"] == SELECT]
    y_rows = [r for rows in groups.values() for r in rows if r["GRCh38_chr"] == "NC_000024.10"]
    require(len(y_rows) == 43 and all(r["MANE_status"] == SELECT for r in y_rows), "Y rows")
    named = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY", "chrM"}
    select_contig = {}
    # A singleton always selects itself. Only parse coding blocks for nontrivial choices.
    candidates = [x for grp in groups.values() if len(grp) > 1 for x in grp]
    ids = {x["Ensembl_nuc"] for x in candidates}
    loc, ranges = {}, defaultdict(list)
    with gzip.open(files["ensembl_genomic.gtf"], "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom, _, kind, lo, hi, _, strand, _, attr = line.split("\t")
            if kind == "transcript":
                tid = attr.split('transcript_id "')[1].split('"')[0]
                require(tid not in select_contig, f"Duplicate transcript {tid}")
                select_contig[tid] = chrom
            if kind != "CDS":
                continue
            tid = attr.split('transcript_id "')[1].split('"')[0]
            if tid in ids:
                require(loc.setdefault(tid, (chrom, strand)) == (chrom, strand), tid)
                ranges[tid].append((int(lo), int(hi)))
    require(set(ranges) == ids, "Coding coverage of all alternative transcripts")
    off = [r for r in select if select_contig[r["Ensembl_nuc"]] not in named]
    require(len(off) == 64, "Named chromosome exclusions")
    (shank,) = [r for r in off if r["symbol"] == "SHANK3"]
    require(
        (shank["GRCh38_chr"], shank["RefSeq_nuc"], select_contig[shank["Ensembl_nuc"]])
        == ("NW_015148969.2", "NM_001372044.2", "chr22_KQ759762v2_fix"),
        "SHANK3 patch",
    )
    print("43 Y records, all Select. 64 Select models off named chromosomes, including SHANK3.")
    coordinates = {t: {base for lo, hi in v for base in range(lo, hi + 1)} for t, v in ranges.items()}
    for t, v in ranges.items():
        require(len(coordinates[t]) == sum(hi - lo + 1 for lo, hi in v), f"Overlapping CDS in {t}")

    def identity(row):
        return (row["RefSeq_nuc"], row["Ensembl_nuc"])

    def positions(row):
        return coordinates[row["Ensembl_nuc"]]

    counts = Counter()
    footprint = Counter()
    ranking = Counter()
    seen, ties = [], []
    for g, rows in groups.items():
        if len(rows) == 1:
            continue
        first = rows[0]
        (gold,) = [x for x in rows if x["MANE_status"] == SELECT]
        for alt in rows:
            if alt is gold:
                continue
            require(alt["MANE_status"] == PLUS, "Status")
            require(loc[gold["Ensembl_nuc"]] == loc[alt["Ensembl_nuc"]], "Different contig or strand")
            x, y = positions(gold), positions(alt)
            footprint[(bool(x - y), bool(y - x))] += 1

        # Longest means the GTF CDS union within a gene. If Select ties for longest it wins.
        top = max(len(positions(r)) for r in rows)
        longest = [r for r in rows if len(positions(r)) == top]
        if gold in longest:
            choice = gold
            ranking["tie" if len(longest) > 1 else "Select"] += 1
            if len(longest) > 1:
                require(len(rows) == len(longest) == 2, "Unexpected tie structure")
                (alt,) = [r for r in rows if r is not gold]
                ties.append(
                    dict(
                        gene_id=g,
                        symbol=gold["symbol"],
                        tied_GTF_CDS_bp=top,
                        select_refseq=gold["RefSeq_nuc"],
                        plus_refseq=alt["RefSeq_nuc"],
                        first_tied_status=longest[0]["MANE_status"],
                        last_tied_status=longest[-1]["MANE_status"],
                    )
                )
        else:
            (choice,) = longest
            ranking["Plus"] += 1
            counts["longer_loses_positions"] += bool(positions(gold) - positions(choice))
        a = identity(first) != identity(gold)
        b = identity(choice) != identity(gold)
        counts["first"] += a
        counts["longest"] += b
        counts["overlap"] += a and b
        counts["direct"] += identity(first) != identity(choice)
        if a or b:
            reason = (
                "first_only"
                if not b
                else (
                    "longest_only"
                    if not a
                    else (
                        "same_alternative"
                        if identity(first) == identity(choice)
                        else "different_alternatives"
                    )
                )
            )
            rec = {
                "gene_id": g,
                "symbol": gold["symbol"],
                "difference_from_select": reason,
                "first_vs_longest_disagree": int(identity(first) != identity(choice)),
            }
            for k, r in [("select", gold), ("first", first), ("longest", choice)]:
                rec[k + "_refseq"], rec[k + "_enst"] = identity(r)
                rec[k + "_CDS_bp"] = len(positions(r))
            rec["select_bp_absent_from_longest"] = len(positions(gold) - positions(choice))
            rec["longest_bp_absent_from_select"] = len(positions(choice) - positions(gold))
            seen.append(rec)
    require(ranking == {"Select": 37, "Plus": 28, "tie": 8}, "Longest-CDS ties")
    require(
        {r["symbol"] for r in ties}
        == {"CACNA1C", "DNM1", "GATA2", "GRIA3", "NEB", "SCN2A", "SCN8A", "SLC39A14"},
        "Tie genes",
    )
    first_tie = ranking["Plus"] + sum(x["first_tied_status"] == PLUS for x in ties)
    last_tie = ranking["Plus"] + sum(x["last_tied_status"] == PLUS for x in ties)
    require((first_tie, last_tie) == (31, 33), "File-order tie rules")
    require(
        counts
        == {"first": 28, "longest": 28, "overlap": 12, "direct": 33, "longer_loses_positions": 17},
        "Rule comparison",
    )
    require(
        footprint == {(True, True): 61, (False, True): 11, (True, False): 1, (False, False): 1},
        "Footprints",
    )
    require(
        Counter(x["difference_from_select"] for x in seen)
        == {
            "same_alternative": 11,
            "different_alternatives": 1,
            "first_only": 16,
            "longest_only": 16,
        },
        "Decomposition",
    )
    require(
        [x["symbol"] for x in seen if x["difference_from_select"] == "different_alternatives"]
        == ["GNAS"],
        "GNAS",
    )
    for x in seen:
        if x["symbol"] == "KRAS":
            require(
                (
                    x["select_CDS_bp"],
                    x["longest_CDS_bp"],
                    x["select_bp_absent_from_longest"],
                    x["longest_bp_absent_from_select"],
                )
                == (564, 567, 114, 117),
                "KRAS",
            )
    print("73 multi-row genes: Select uniquely longest 37, Plus uniquely longest 28, ties 8.")
    print(
        f"Longest CDS with first/last file-order ties: {first_tie} / {last_tie} differences from Select."
    )
    print("First and longest CDS (Select wins ties): each differs from Select at 28 genes.")
    print("12 overlapping genes, 11 identical alternative choices, different Plus choices at GNAS.")
    print(
        "Direct differences: 16 + 16 + 1 = 33. Of 28 strictly longer choices, 17 lose some Select positions."
    )
    print(
        "74 pairs: 61 have exclusive CDS positions on both sides, 11 Plus supersets, 1 subset, 1 equal."
    )
    # New amino-acid labels in the text can be checked without inferring variants.
    proteins = {}
    for provider, key in [("refseq", "RefSeq_prot"), ("ensembl", "Ensembl_prot")]:
        proteins[key] = get_proteins(files[provider + "_protein.faa"], {r[key] for r in candidates})
    for x in candidates:
        require(
            proteins["RefSeq_prot"][x["RefSeq_prot"]] == proteins["Ensembl_prot"][x["Ensembl_prot"]],
            x["symbol"],
        )
    for g, target in [
        ("GeneID:6334", [(207, "V", "I"), (212, "D", "N")]),
        ("GeneID:6326", [(209, "D", "N")]),
    ]:
        gp = {x["MANE_status"]: proteins["RefSeq_prot"][x["RefSeq_prot"]] for x in groups[g]}
        require(len(gp[SELECT]) == len(gp[PLUS]), "Protein lengths")
        mismatches = [(i, a, b) for i, (a, b) in enumerate(zip(gp[SELECT], gp[PLUS]), 1) if a != b]
        require(mismatches == target, g)
        print(groups[g][0]["symbol"], "1-based position, Select, Plus:", mismatches)
    for target_path, records in [(dest, seen), (tie_dest, ties)]:
        if target_path is None:
            continue
        with target_path.open("x", encoding="utf-8", newline="") as out:
            w = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(records)
        print("Wrote", target_path, "with", len(records), "genes.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path("cache"))
    p.add_argument("--out", type=Path, help="New CSV path. Omit for checks only.")
    p.add_argument("--ties-out", type=Path, help="New CSV path for the eight ties.")
    args = p.parse_args()
    audit(args.cache, args.out, args.ties_out)
