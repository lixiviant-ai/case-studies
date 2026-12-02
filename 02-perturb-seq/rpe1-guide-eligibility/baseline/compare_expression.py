"""Descriptive comparison of spliced counts for the prespecified two-gene panel."""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from statsmodels.stats.meta_analysis import combine_effects

from enumerate_cells import ARMS, CONTROL, column, observations


def compare(path, output):
    cells = observations(path)
    genes = ["ANKRD17", "ANLN"]
    with h5py.File(path) as source:
        node = source["layers/spliced"]
        assert node.attrs["encoding-type"] == "csr_matrix"
        counts = csr_matrix((node["data"][:], node["indices"][:], node["indptr"][:]),
                            shape=tuple(node.attrs["shape"]))
        names = list(column(source["var"][source["var"].attrs["_index"]]))
        cells[genes] = counts[:, [names.index(g) for g in genes]].toarray()
    kept = cells[cells["include"]]
    details = []
    for batch, group in kept.groupby("gem_group", observed=True):
        for target in ARMS[1:]:
            control = group[group["gene"] == CONTROL]
            treated = group[group["gene"] == target]
            if min(len(control), len(treated)) < 24:
                continue
            for gene in genes:
                c, t = control[gene], treated[gene]
                mc, mt = c.mean(), t.mean()
                if min(mc, mt) <= 0:
                    raise ValueError("Cannot take log of zero mean.")
                variance = c.var() / (len(c) * mc**2) + t.var() / (len(t) * mt**2)
                details.append(dict(batch=batch, target=target, gene=gene, controls=len(c),
                                    treated=len(t), control_mean=mc, treated_mean=mt,
                                    difference=mt-mc, log_ratio=np.log(mt/mc), variance=variance))
    output.mkdir(parents=True, exist_ok=True)
    details = pd.DataFrame(details)
    details.to_csv(output / "batch_expression.csv", index=False)
    rows = []
    for (target, gene), sub in details.groupby(["target", "gene"]):
        if (sub.variance <= 0).any():
            raise ValueError("Positive sampling variance required.")
        pooled = combine_effects(sub.log_ratio.to_numpy(), sub.variance.to_numpy(), method_re="chi2")
        estimate = pooled.mean_effect_re if pooled.tau2 > 0 else pooled.mean_effect_fe
        rows.append(dict(target=target, gene=gene, batches=len(sub), log_spliced_fold=estimate))
    pd.DataFrame(rows).to_csv(output / "expression.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("h5ad", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    compare(args.h5ad, args.output)
