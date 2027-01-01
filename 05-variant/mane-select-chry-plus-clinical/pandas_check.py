"""Independent row-selection check. Run after replay.py with pandas 2.2.3."""

from pathlib import Path
import hashlib
import pandas as pd

root = Path(__file__).resolve().parent
path = root / "cache" / "MANE.GRCh38.v1.5.summary.txt.gz"
if (
    hashlib.sha256(path.read_bytes()).hexdigest()
    != "d10ace2720681a3b2e0eefd9da4f551274a6b4141ac9bfd6a2565dfb6e9ad55c"
):
    raise ValueError("Expected the pinned summary")
df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
key = "#NCBI_GeneID"
cols = ["RefSeq_nuc", "Ensembl_nuc"]
gold = df.loc[df.MANE_status.eq("MANE Select")].set_index(key, verify_integrity=True)[cols]
t = pd.read_csv(root / "tables" / "substitutions.csv", dtype=str)
if len(gold) != 19363 or set(gold.index) != set(df[key]):
    raise ValueError("GeneID coverage")
for reverse, source in [(False, df), (True, df.iloc[::-1])]:
    pd.testing.assert_frame_equal(
        source[source.MANE_status.eq("MANE Select")]
        .set_index(key, verify_integrity=True)[cols]
        .sort_index(),
        gold.sort_index(),
    )
    for keep in ("first", "last"):
        rule = {"first": "last", "last": "first"}[keep] if reverse else keep
        test = source.drop_duplicates(key, keep=keep).set_index(key, verify_integrity=True)[cols]
        if set(test.index) != set(gold.index):
            raise ValueError("Key set changed")
        test = test.loc[gold.index]
        bad = test.ne(gold).any(axis=1)
        want = t[t.keep == rule].set_index("gene_id")
        want.index.name = key
        for x, prefix in [(test, "plus"), (gold, "select")]:
            expected = want[[prefix + "_refseq", prefix + "_enst"]].copy()
            expected.columns = cols
            pd.testing.assert_frame_equal(x.loc[bad].sort_index(), expected.sort_index())
        print(
            f"pandas {pd.__version__} | reversed {reverse} | {keep} | {len(test)} genes | {bad.sum()} substitutions"
        )
