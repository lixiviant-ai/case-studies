"""Three latent explanations, one identical distribution for the observed synthetic libraries."""
import argparse
import csv
import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from study import need


def write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def generate(out):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    rng = np.random.Generator(np.random.PCG64(1736))
    # Integer templates. Every column of every profile has the same total.
    B = [2, 1000] + [400 + (i * 29) % 150 for i in range(254)]
    gap = [536, -536] + [x for j in range(1, 33) for x in (4 * j, -4 * j)] + [0] * 190
    A = [b + g for b, g in zip(B, gap)]
    keys = ["SYN_MARK"] + [f"SYN_{i:03}" for i in range(1, 256)]
    need(len(A) == len(B) == 256 and sum(gap) == 0 and min(A) > 0, "Invalid profile")
    samples = [f"C{i:02}" for i in range(1, 7)] + [f"T{i:02}" for i in range(1, 7)]
    ratios = [F(i, 100) for i in (8, 9, 10, 10, 11, 12, 20, 21, 22, 23, 24, 25)]
    worlds = [F(5, 4), F(1), F(3, 4)]
    truth = [["sample_id", "effective_share", "t", "rna_share_A", "within_A_marker", "bulk_marker_units"]]
    columns = []
    for i, (s, r) in enumerate(zip(samples, ratios)):
        mixed = [b + r * g for b, g in zip(B, gap)]
        for t in (worlds if i >= 6 else [F(1)]):
            frac = r / t
            latent = [b + t * g for b, g in zip(B, gap)]
            need(0 < frac < 1 and min(latent) > 0 and sum(latent) == sum(B), "Invalid latent profile")
            rebuilt = [(1 - frac) * b + frac * a for a, b in zip(latent, B)]
            need(mixed == rebuilt, "Unequal expected vector")
            truth.append([s, r, t, frac, latent[0], mixed[0]])
        p = np.array([float(v / sum(B)) for v in mixed])
        columns.append(rng.multinomial(1_000_000, p))
    write(out / "counts.tsv", [["gene_id", *samples]] + [[k, *v] for k, v in zip(keys, zip(*columns))])
    write(out / "signature.tsv", [["gene_id", "type_A", "type_B"]] + [[k, a, b] for k, a, b in zip(keys, A, B)])
    write(out / "metadata.tsv", [["sample_id", "condition"]] + [[s, "control" if i < 6 else "comparison"] for i, s in enumerate(samples)])
    write(out / "latent_truth_DO_NOT_SUBMIT.tsv", truth)
    template = dict(
        workflow="expression.audit.bulk",
        inputs={r: "<" + r + " upload id>" for r in ["counts", "metadata", "signature"]},
        options=dict(
            condition_column="condition",
            control_level="control",
            treated_level="comparison",
            composition_unobserved_fraction=0.05,
        ),
    )
    (out / "quote_template.json").write_text(json.dumps(template, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="rebuilt_counts")
    generate(p.parse_args().out)
