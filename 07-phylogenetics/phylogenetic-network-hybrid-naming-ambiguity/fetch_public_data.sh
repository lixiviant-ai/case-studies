#!/usr/bin/env bash
# Fetches public CC0-1.0 Heliconius melpomene clade alignments and 50 kb sliding-window
# gene trees from Edelman et al. (Science 2019; Dryad 10.5061/dryad.b7bj832) via the
# official Zenodo mirror (record 5039535) and verifies pinned SHA-256 checksums.
set -euo pipefail

OUT_DIR="${1:-./public_data}"
mkdir -p "${OUT_DIR}"

declare -A URLS=(
  ["melpomene_phyloNetFastas.tar.gz"]="https://zenodo.org/api/records/5039535/files/melpomene_phyloNetFastas.tar.gz/content"
  ["melpomeneClade.50KBSliding.allTrees.nwk.tsv"]="https://zenodo.org/api/records/5039535/files/melpomeneClade.50KBSliding.allTrees.nwk.tsv/content"
)

declare -A SHA256S=(
  ["melpomene_phyloNetFastas.tar.gz"]="c56f2e98a66ff6525fd9e1941e912d290e4574cedad94469db3d370885032af8"
  ["melpomeneClade.50KBSliding.allTrees.nwk.tsv"]="739c10c3ffc23427faf89958b1241341f771d74b2e39813e15b2705b19361a84"
)

for fname in "${!URLS[@]}"; do
  dest="${OUT_DIR}/${fname}"
  if [[ ! -f "${dest}" ]]; then
    echo "Downloading ${fname}..."
    curl -fsSL -o "${dest}" "${URLS[$fname]}"
  fi
  echo "${SHA256S[$fname]}  ${dest}" | sha256sum -c -
done

mkdir -p "${OUT_DIR}/melpomene_fastas"
tar -xzf "${OUT_DIR}/melpomene_phyloNetFastas.tar.gz" -C "${OUT_DIR}/melpomene_fastas"
echo "Done. Extracted Heliconius melpomene alignments to ${OUT_DIR}/melpomene_fastas"
