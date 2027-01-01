"""Rebuild the MANE v1.5 reference comparison. Python 3.12, standard library."""

import argparse
import csv
import gzip
import hashlib
import json
import re
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from itertools import product
from math import prod

ROOT = Path(__file__).resolve().parent
KEY = "#NCBI_GeneID"
NAMES = (KEY, "RefSeq_nuc", "Ensembl_nuc")
SELECT, PLUS = "MANE Select", "MANE Plus Clinical"
NAMED = {f"chr{x}" for x in [*range(1, 23), "X", "Y", "M"]}
BASE = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/"
SOURCES = json.loads((ROOT / "sources.json").read_text(encoding="utf-8"))


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def fetch_files(cache, fetch=False):
    cache.mkdir(exist_ok=True, parents=True)
    for name, meta in SOURCES.items():
        f = cache / name
        if not f.exists() and fetch:
            for folder in ("release_1.5", "current"):
                try:
                    with urllib.request.urlopen(BASE + folder + "/" + name, timeout=90) as src:
                        b = src.read(meta["bytes"] + 1)
                except OSError as ex:
                    print(f"{name} in {folder} unavailable ({ex})")
                    continue
                if hashlib.sha256(b).hexdigest() == meta["sha256"]:
                    f.write_bytes(b)
                    break
                print(f"Unexpected content in {folder}. Ignoring.")
        require(f.is_file(), f"Missing {f}. Use --fetch or copy the exact version to the cache.")
        b = f.read_bytes()
        require(
            hashlib.sha256(b).hexdigest() == meta["sha256"] and len(b) == meta["bytes"],
            f"Source mismatch in {f}",
        )
        require(
            hashlib.md5(b, usedforsecurity=False).hexdigest() == meta["ncbi_md5"],
            f"Publisher checksum differs for {f}",
        )
    print(f"Confirmed {len(SOURCES)} inputs against the pinned release checksums.")


def fasta(path):
    seqs, key, lines = {}, None, []
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                if key is not None:
                    seqs[key] = "".join(lines)
                key, lines = line[1:].split()[0], []
                require(key not in seqs, "Repeated protein ID " + key)
            else:
                lines.append(line.strip())
        seqs[key] = "".join(lines)
    return seqs


def gff_fields(a):
    return dict(v.split("=", 1) for v in a.strip(";").split(";") if "=" in v)


def features(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            ch, _, kind, start, end, _, strand, phase, attrs = line.rstrip("\r\n").split("\t")
            yield ch, kind, int(start), int(end), strand, phase, attrs


def ensembl(path, gtf):
    spans, parts = {}, defaultdict(lambda: defaultdict(list))
    for ch, kind, a, b, strand, phase, attrs in features(path):
        if kind not in {"transcript", "CDS", "exon", "stop_codon"}:
            continue
        if gtf:
            t = attrs.split('transcript_id "')[1].split('"')[0]
            if kind == "transcript":
                tags = re.findall(r'tag "([^"]+)"', attrs)
                rid = re.search(r'db_xref "RefSeq:([^"]+)"', attrs)[1]
        else:
            fields = gff_fields(attrs)
            t = fields["transcript_id"]
            require(fields["ID" if kind == "transcript" else "Parent"] == t, f"Unmatched parent {t}")
            if kind == "transcript":
                tags = fields["tag"].split(",")
                rid = fields["Dbxref"].split("RefSeq:")[1].split(",")[0]
        if kind == "transcript":
            require(t not in spans, f"Repeated transcript {t}")
            [status] = [x.replace("_", " ") for x in tags if x.startswith("MANE_")]
            spans[t] = (ch, a, b, strand, status, rid)
        else:
            require(t in spans and spans[t][0] == ch and spans[t][3] == strand, f"Inconsistent locus {t}")
            parts[t][kind].append((a, b, phase))
    require(set(parts) == set(spans), "Feature or transcript list differs")
    for t, obj in parts.items():
        for k, iv in obj.items():
            iv.sort(reverse=spans[t][3] == "-")
            coords = sorted(iv)
            require(all(p[1] < q[0] for p, q in zip(coords, coords[1:])), f"Overlapping {k} rows {t}")
    return spans, dict(parts)


def refseq(path, lookup, spans):
    parents, members, cds, exons = {}, set(), defaultdict(list), defaultdict(list)
    exception = False
    for ch, kind, a, b, strand, phase, attrs in features(path):
        if kind == "gene":
            continue
        fields = gff_fields(attrs)
        if fields["ID"].startswith("rna-"):
            rid = fields["transcript_id"]
            require(fields["ID"] not in parents and rid not in members, f"Repeated transcript {rid}")
            parents[fields["ID"]] = rid
            members.add(rid)
            entry = lookup[rid]
            require(spans[entry["Ensembl_nuc"]][0] == ch, f"RefSeq contig {rid}")
            require(
                (fields["tag"], strand, a, b)
                == (
                    entry["MANE_status"],
                    entry["chr_strand"],
                    int(entry["chr_start"]),
                    int(entry["chr_end"]),
                ),
                f"RefSeq metadata {rid}",
            )
            require("Ensembl:" + entry["Ensembl_nuc"] in fields["Dbxref"].split(","), f"RefSeq pair {rid}")
        elif kind in ("CDS", "exon"):
            rid = parents[fields["Parent"]]
            locus = spans[lookup[rid]["Ensembl_nuc"]]
            require((ch, strand) == (locus[0], locus[3]), f"RefSeq feature location {rid}")
            (cds if kind == "CDS" else exons)[rid].append((a, b, phase))
            if rid == "NM_001424184.1" and "stop codon completed" in attrs:
                exception = True
    require(members == set(lookup) and exception, "RefSeq membership or TMEM247 exception")
    return cds, exons


def lengths(iv):
    return tuple(b - a + 1 for a, b, _ in iv)


def positions(iv):
    return {i for a, b, _ in iv for i in range(a, b + 1)}


def outer(iv):
    return (min(a for a, b, p in iv), max(b for a, b, p in iv)) if iv else (0, 0)


def triplet(n):
    return n > 0 and n % 3 == 0


def as_ranges(points):
    # Maximal 1-based closed intervals, in ascending genomic order.
    acc = []
    for n in sorted(points):
        if acc and n == acc[-1][1] + 1:
            acc[-1][1] = n
        else:
            acc.append([n, n])
    return "|".join(f"{a}-{b}" for a, b in acc)


def write(out, name, rows, cols=None, sep=","):
    with (out / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f, fieldnames=cols or list(rows[0]), delimiter=sep, lineterminator="\n", extrasaction="ignore"
        )
        w.writeheader()
        w.writerows(rows)


def analyze(cache, out):
    def source(x):
        return cache / ("MANE.GRCh38.v1.5." + x + ".gz")

    with gzip.open(source("summary.txt"), "rt", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    by_r = {r["RefSeq_nuc"]: r for r in rows}
    by_t = {r["Ensembl_nuc"]: r for r in rows}
    require(len(rows) == len(by_r) == len(by_t) == 19437, "Catalog keys")
    require(Counter(r["MANE_status"] for r in rows) == {SELECT: 19363, PLUS: 74}, "Status counts")
    chosen = {r[KEY]: r for r in rows if r["MANE_status"] == SELECT}
    by_id = defaultdict(list)
    for r in rows:
        by_id[r[KEY]].append(r)
    require(len(chosen) == 19363 and set(chosen) == set(by_id), "Select is not one per GeneID")
    spans, parts = ensembl(source("ensembl_genomic.gff"), False)
    require(set(spans) == set(by_t), "Ensembl GFF transcript keys")
    gff = parts
    gtf_spans, parts = ensembl(source("ensembl_genomic.gtf"), True)
    require(gtf_spans == spans, "GTF/GFF transcript metadata")
    lengths_delta = Counter()
    rc, rx = refseq(source("refseq_genomic.gff"), by_r, spans)
    proteins = fasta(source("refseq_protein.faa"))
    ens_proteins = fasta(source("ensembl_protein.faa"))
    require(
        set(proteins) == {r["RefSeq_prot"] for r in rows if r["RefSeq_prot"]}, "RefSeq FASTA membership"
    )
    require(
        set(ens_proteins) == {r["Ensembl_prot"] for r in rows if r["Ensembl_prot"]},
        "Ensembl FASTA membership",
    )

    def iv(r, k="CDS"):
        return parts[r["Ensembl_nuc"]].get(k, [])

    def aa(r):
        return proteins.get(r["RefSeq_prot"], "")

    comp, exclusions, membership = [], [], []
    for t, r in by_t.items():
        rid = r["RefSeq_nuc"]
        ch, a, b, strand, status, sid = spans[t]
        require(
            (a, b, strand, status, sid)
            == (int(r["chr_start"]), int(r["chr_end"]), r["chr_strand"], r["MANE_status"], rid),
            f"Ensembl metadata {t}",
        )
        require((ch == "chrY") == (r["GRCh38_chr"] == "NC_000024.10"), f"Y alias {t}")
        require((ch in NAMED) == r["GRCh38_chr"].startswith("NC_"), f"Named chromosome in frozen file {t}")
        require(
            sorted((u, v) for u, v, _ in rx[rid]) == sorted((u, v) for u, v, _ in iv(r, "exon")),
            f"Exon disagreement {rid}",
        )
        n = sum(lengths(iv(r)))
        ref_n = sum(lengths(rc[rid]))
        require(
            iv(r, "exon") == gff[t]["exon"] and iv(r, "stop_codon") == gff[t].get("stop_codon", []),
            "Exon or stop disagreement " + t,
        )
        gff_cds = gff[t].get("CDS", [])
        lengths_delta[sum(lengths(gff_cds)) - n] += 1
        require(
            positions(gff_cds) == positions(iv(r)) | positions(iv(r, "stop_codon")),
            "Ensembl stop convention " + t,
        )
        require(positions(gff_cds) == positions(rc[rid]), "RefSeq CDS disagreement " + rid)
        require(triplet(sum(lengths(gff_cds))) == triplet(n), "GFF triplet check")
        require(
            (n > 0) == (ref_n > 0) == bool(r["RefSeq_prot"]) and triplet(n) == triplet(ref_n),
            f"CDS eligibility {t}",
        )
        require(aa(r) == ens_proteins.get(r["Ensembl_prot"], ""), f"Protein mismatch between providers {t}")
        r["chrom"], r["CDS_bp"] = ch, n
        r["reason"] = (
            "off_list" if ch not in NAMED else "no_CDS" if n == 0 else "nontriplet" if n % 3 else ""
        )
        if status == SELECT and r["reason"]:
            exclusions.append(r)
        if status == PLUS or ch == "chrY":
            require(not r["reason"] and (status == PLUS) != (ch == "chrY"), "Y/Plus eligibility")
            membership.append(dict(**r, change="removed" if ch == "chrY" else "added"))
    require(lengths_delta == {3: 19366, 0: 71}, "GFF minus GTF lengths")
    print("Reconciled RefSeq, Ensembl, summary, CDS eligibility and protein identifiers.")
    require(
        Counter(r["reason"] for r in exclusions) == {"off_list": 64, "no_CDS": 70, "nontriplet": 1},
        "Exclusion counts",
    )
    require(
        [(r["RefSeq_nuc"], r["CDS_bp"]) for r in exclusions if r["reason"] == "nontriplet"]
        == [("NM_001424184.1", 659)],
        "TMEM247",
    )
    require(Counter(x["change"] for x in membership) == {"removed": 43, "added": 74}, "Membership changes")
    filters = []
    for include_plus in (False, True):
        for include_y in (True, False):
            ok = [
                r
                for r in rows
                if not r["reason"]
                and (include_plus or r["MANE_status"] == SELECT)
                and (include_y or r["chrom"] != "chrY")
            ]
            filters.append(
                dict(
                    plus_included=include_plus,
                    chrY_included=include_y,
                    transcripts=len(ok),
                    distinct_gene_ids=len({r[KEY] for r in ok}),
                )
            )
    require([r["transcripts"] for r in filters] == [19228, 19185, 19302, 19259], "Four policies")
    for keep, index in (("first", 0), ("last", -1)):
        for g, s in chosen.items():
            p = by_id[g][index]
            if p is s:
                continue
            require(
                p["MANE_status"] == PLUS
                and p["chrom"] == s["chrom"]
                and p["chr_strand"] == s["chr_strand"],
                "Pair scope",
            )
            x, y = positions(iv(s)), positions(iv(p))
            common = sum(max(0, min(b, d) - max(a, c) + 1) for a, b, _ in iv(s) for c, d, _ in iv(p))
            require(
                common == len(x & y) and len(x) == s["CDS_bp"] and len(y) == p["CDS_bp"], "Interval check"
            )
            for r in [s, p]:
                # Check each footprint after including explicit GTF stop-codon rows.
                require(
                    positions(rc[r["RefSeq_nuc"]]) == positions(iv(r)) | positions(iv(r, "stop_codon")),
                    "Stop convention " + r["symbol"],
                )
            sx, py = (positions(rc[row["RefSeq_nuc"]]) for row in (s, p))
            span = (s["chr_start"], s["chr_end"]) == (p["chr_start"], p["chr_end"])
            ex = lengths(iv(s, "exon")) == lengths(iv(p, "exon"))
            coding = lengths(iv(s)) == lengths(iv(p))
            same_bounds = outer(iv(s)) == outer(iv(p))
            ps, pp = aa(s), aa(p)
            eq = len(ps) == len(pp)
            compact = span and ex and coding and same_bounds and eq
            comp.append(
                dict(
                    keep=keep,
                    gene_id=g,
                    symbol=s["symbol"],
                    chrom=s["chrom"],
                    strand=s["chr_strand"],
                    select_refseq=s["RefSeq_nuc"],
                    plus_refseq=p["RefSeq_nuc"],
                    select_enst=s["Ensembl_nuc"],
                    plus_enst=p["Ensembl_nuc"],
                    select_protein=s["RefSeq_prot"],
                    plus_protein=p["RefSeq_prot"],
                    select_ensp=s["Ensembl_prot"],
                    plus_ensp=p["Ensembl_prot"],
                    select_start=s["chr_start"],
                    select_end=s["chr_end"],
                    plus_start=p["chr_start"],
                    plus_end=p["chr_end"],
                    same_span=span,
                    same_ordered_exon_lengths=ex,
                    same_outer_CDS=same_bounds,
                    same_ordered_CDS_lengths=coding,
                    select_exons=len(iv(s, "exon")),
                    plus_exons=len(iv(p, "exon")),
                    select_spliced_bp=sum(lengths(iv(s, "exon"))),
                    plus_spliced_bp=sum(lengths(iv(p, "exon"))),
                    select_CDS_bp=len(x),
                    plus_CDS_bp=len(y),
                    shared_CDS_bp=common,
                    select_only_bp=len(x - y),
                    plus_only_bp=len(y - x),
                    gff_select_only_bp=len(sx - py),
                    gff_plus_only_bp=len(py - sx),
                    select_only_intervals=as_ranges(x - y),
                    plus_only_intervals=as_ranges(y - x),
                    select_aa=len(ps),
                    plus_aa=len(pp),
                    same_protein=ps == pp,
                    aa_mismatches_if_equal_length=sum(u != v for u, v in zip(ps, pp)) if eq else "",
                    same_length_profile=compact,
                )
            )
    require(Counter(c["keep"] for c in comp) == {"first": 28, "last": 46}, "Order counts")
    require(
        {c["plus_refseq"] for c in comp} == {r["RefSeq_nuc"] for r in rows if r["MANE_status"] == PLUS},
        "All 74 Plus comparisons",
    )
    require({c["symbol"] for c in comp if len(by_id[c["gene_id"]]) > 2} == {"GNAS"}, "GNAS")
    require(
        (
            len({c["gene_id"] for c in comp}),
            sum(c["same_span"] for c in comp),
            sum(c["same_span"] and c["plus_only_bp"] > 0 for c in comp),
            sum(c["plus_only_bp"] > 0 for c in comp),
        )
        == (73, 36, 35, 72),
        "CDS totals",
    )
    require([c["symbol"] for c in comp if c["same_protein"]] == ["GATA2"], "Protein control")
    require(
        [c["symbol"] for c in comp if c["select_only_bp"] + c["plus_only_bp"] == 0] == ["GATA2"],
        "CDS control",
    )
    require(
        [c["symbol"] for c in comp if c["same_span"] and not c["plus_only_bp"]] == ["NF1"],
        "One-sided control",
    )
    require(
        [
            (c["select_only_bp"], c["plus_only_bp"], c["gff_select_only_bp"], c["gff_plus_only_bp"])
            for c in comp
            if c["symbol"] == "KRAS"
        ]
        == [(114, 117, 117, 120)],
        "KRAS convention",
    )
    seven = sorted((c for c in comp if c["same_length_profile"]), key=lambda c: c["symbol"])
    require(
        {c["symbol"]: c["aa_mismatches_if_equal_length"] for c in seven}
        == dict(CACNA1C=22, DNM1=15, GRIA3=9, NEB=28, SCN2A=1, SCN8A=2, SLC39A14=20),
        "Seven equal-length pairs",
    )
    hidden = {c["gene_id"]: by_r[c["plus_refseq"]] for c in seven}
    require(len(hidden) == 7 and len({c["gene_id"] for c in comp}) == 73, "Distinct genes")

    # Compare 19,363-row lists after removing accessions, status, actual block locations and sequences.
    def summary(r):
        return (
            r[KEY],
            r["symbol"],
            r["GRCh38_chr"],
            r["chr_strand"],
            r["chr_start"],
            r["chr_end"],
            lengths(iv(r, "exon")),
            outer(iv(r)),
            lengths(iv(r)),
            len(aa(r)),
        )

    # Count gene-keyed selections, ignoring row order. The allowed choices are independent across keys.
    require(Counter(map(len, by_id.values())) == {1: 19290, 2: 72, 3: 1}, "Group size distribution")
    unrestricted = prod(map(len, by_id.values()))
    require(unrestricted == 3 * 2**72, "Unrestricted choices")
    choices = {g: [row for row in rs if summary(row) == summary(chosen[g])] for g, rs in by_id.items()}
    require(Counter(map(len, choices.values())) == {1: 19356, 2: 7}, "Matching alternatives by gene")
    varying = [rs for rs in choices.values() if len(rs) > 1]
    require({rs[0][KEY] for rs in varying} == set(hidden), "Varying genes")
    # The other 19,356 rows are fixed. Enumerate only the varying part of each full list.
    options = list(product(*varying))
    require(len(options) == prod(map(len, choices.values())) == 128, "List count")
    require(len({tuple(summary(r) for r in option) for option in options}) == 1, "Identical summaries")
    require(len({tuple(aa(r) for r in option) for option in options}) == 128, "Distinct protein lists")
    require(
        len({tuple(r["RefSeq_nuc"] for r in option) for option in options}) == 128,
        "Distinct accession lists",
    )
    print(
        f"One row per GeneID gives {unrestricted:,} lists. Exactly {len(options)} match every defined summary, with 128 distinct protein lists."
    )
    alt = [hidden.get(g, r) for g, r in chosen.items()]
    require(
        list(map(summary, chosen.values())) == list(map(summary, alt)),
        "Constructed substitution should preserve all summary fields",
    )
    require(sum(aa(a) != aa(b) for a, b in zip(chosen.values(), alt)) == 7, "Protein string differences")
    details = []
    for c in seven:
        for typ in ("select", "plus"):
            r = by_r[c[typ + "_refseq"]]
            for kind in ("exon", "CDS"):
                for i, (a, b, phase) in enumerate(iv(r, kind), 1):
                    details.append(
                        dict(
                            symbol=r["symbol"],
                            status=r["MANE_status"],
                            refseq=r["RefSeq_nuc"],
                            enst=r["Ensembl_nuc"],
                            chrom=r["chrom"],
                            strand=r["chr_strand"],
                            feature=kind,
                            ordinal_5to3=i,
                            start_1based=a,
                            end_inclusive=b,
                            length_bp=b - a + 1,
                            phase=phase,
                        )
                    )
    out.mkdir(parents=True, exist_ok=True)
    records = [KEY, "symbol", "RefSeq_nuc", "Ensembl_nuc", "chrom", "CDS_bp", "MANE_status"]
    write(out, "pairs.csv", comp)
    write(out, "seven.csv", seven)
    write(out, "blocks.csv", details)
    write(out, "policies.csv", filters)
    write(out, "exclusions.csv", exclusions, records + ["reason"])
    write(out, "membership.csv", membership, records + ["change"])
    write(
        out,
        "substitutions.csv",
        comp,
        ["keep", "gene_id", "symbol", "select_refseq", "plus_refseq", "select_enst", "plus_enst"],
    )
    demos = out / "demo"
    demos.mkdir(exist_ok=True)
    for label, data in [
        ("select", chosen.values()),
        ("first", [v[0] for v in by_id.values()]),
        ("last", [v[-1] for v in by_id.values()]),
        ("constructed_seven", alt),
        ("hg002", [s for s in chosen.values() if not s["reason"]]),
    ]:
        write(demos, label + ".tsv", data, NAMES, "\t")
    print(
        "Rebuilt tables and five local manifests. Seven substitutions preserved all specified summary fields."
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--fetch", action="store_true", help="Download missing public reference inputs from NCBI only"
    )
    p.add_argument("--cache", type=Path, default=ROOT / "cache")
    p.add_argument("--out", type=Path, default=ROOT / "build")
    args = p.parse_args()
    require(args.out.resolve() != (ROOT / "tables").resolve(), "Keep frozen tables separate")
    fetch_files(args.cache, args.fetch)
    analyze(args.cache, args.out)
    for name in ("blocks", "exclusions", "membership", "pairs", "policies", "seven", "substitutions"):
        path = ROOT / "tables" / (name + ".csv")
        require(
            path.read_bytes().replace(b"\r\n", b"\n") == (args.out / path.name).read_bytes(),
            f"Frozen table mismatch {path.name}",
        )
    print("All checks passed.")


if __name__ == "__main__":
    main()
