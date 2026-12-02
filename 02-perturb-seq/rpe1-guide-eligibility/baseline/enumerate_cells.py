"""Count guide eligibility in the Lederer and La Manno medium-panel RPE1 file."""
import argparse
import hashlib
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

CONTROL = "non-targeting"
ARMS = [CONTROL, "TFAM", "SLC1A5"]
SOURCE_SHA256 = "01e32f0397df72279b6a5798e2683b29e8f2e2d9d3afed134834283deb0ab4f4"


def column(node):
    if isinstance(node, h5py.Dataset):
        return node.asstr()[:] if h5py.check_string_dtype(node.dtype) else node[:]
    categories = column(node["categories"])
    codes = node["codes"][:]
    return pd.Categorical.from_codes(codes, categories=categories)


def observations(path):
    with path.open("rb") as source:
        if hashlib.file_digest(source, "sha256").hexdigest() != SOURCE_SHA256:
            raise ValueError("Use the decompressed medium-panel H5AD from record 12517650.")
    with h5py.File(path) as source:
        obs = source["obs"]
        cells = pd.DataFrame({k: column(obs[k]) for k in ["gene", "gem_group", "sgID_AB"]},
                             index=column(obs[obs.attrs["_index"]]))
    if not cells.index.is_unique or cells.isna().any().any():
        raise ValueError("Expected unique cell IDs and complete annotations.")
    calls = cells["sgID_AB"].astype(str)
    cells["guide_count"] = calls.str.count(r"\|") + 1
    cells.loc[calls.isin(["", "No confident call", "No guide molecules"]), "guide_count"] = 0
    in_scope = cells["gene"].isin(ARMS)
    for arm in ARMS:
        labels = calls[cells["gene"] == arm].unique()
        for label in labels:
            if any(not guide.startswith(arm + "_") for guide in label.split("|")):
                raise ValueError(f"Guide annotation needs review for {arm}.")
    cells["include"] = in_scope & cells["guide_count"].isin([1, 2])
    cells["exclude"] = in_scope & cells["guide_count"].eq(1)
    return cells


def enumerate_cells(cells, output):
    output.mkdir(parents=True, exist_ok=True)
    counts = cells.groupby(["gene", "gem_group", "guide_count"], observed=True).agg(
        input_cells=("include", "size"), include=("include", "sum"), exclude=("exclude", "sum"))
    counts.to_csv(output / "by_batch_arm_multiplicity.csv")
    selected = cells["gene"].isin(ARMS)
    rows = []
    for policy in ["exclude", "include"]:
        kept = cells[cells[policy]]
        table = pd.crosstab(kept["gem_group"], kept["gene"]).reindex(columns=ARMS, fill_value=0)
        totals = table.sum()
        matched = table.ge(24).mul(table[CONTROL].ge(24), axis=0).sum()
        rows.append(dict(policy=policy, file_cells=len(cells), in_scope=int(selected.sum()),
                         outside_scope=int((~selected).sum()), retained=len(kept),
                         controls=int(totals[CONTROL]), TFAM=int(totals["TFAM"]),
                         SLC1A5=int(totals["SLC1A5"]), observed_batches=len(table),
                         TFAM_matched=int(matched["TFAM"]), SLC1A5_matched=int(matched["SLC1A5"])))
    summary = pd.DataFrame(rows)
    summary.to_csv(output / "eligibility.csv", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("h5ad", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    enumerate_cells(observations(args.h5ad), args.output)
