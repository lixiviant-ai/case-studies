#!/usr/bin/env python3
"""
Fetch pinned public upstream yeast multi-omics repositories (no third-party .Rda/.RData
files are redistributed in this companion kit):
  1. Hackett et al. (Science 2016): shackett/simmer pinned to commit 7138a45
  2. Shen et al. (Nature Chemical Biology 2024): yihuishen/metabolic_flux_regulation (Apache-2.0)
"""
import pathlib, subprocess, sys

ROOT = pathlib.Path(__file__).parent / "upstream_inputs"
ROOT.mkdir(parents=True, exist_ok=True)


def run(cmd, cwd=None):
    print("+", " ".join(cmd))
    subprocess.run(cmd, cwd=cwd, check=True)


def main():
    simmer_dir = ROOT / "simmer"
    if not simmer_dir.exists():
        run(["git", "clone", "https://github.com/shackett/simmer.git", str(simmer_dir)])
    run(["git", "checkout", "7138a45"], cwd=str(simmer_dir))

    shen_dir = ROOT / "metabolic_flux_regulation"
    if not shen_dir.exists():
        run(["git", "clone", "--depth", "1", "https://github.com/yihuishen/metabolic_flux_regulation.git", str(shen_dir)])

    print("\nFetched public yeast datasets into:", ROOT)
    print("  - Hackett et al. (2016) data/reactionForms.rda")
    print("  - Shen et al. (2024) Sace_Isor_flux_regulation/flux_enzyme_correlation_20220128.RData")


if __name__ == "__main__":
    main()
