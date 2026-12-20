#!/usr/bin/env bash
# Fetch upstream public archives with pinned SHA-256 verification.
# Third-party patient data files are never redistributed in this repository.
set -euo pipefail

OUT_DIR="${1:-./raw_public_data}"
mkdir -p "$OUT_DIR"

HGSOC_URL="https://zenodo.org/api/records/15065504/files/HGSOC.tar.gz/content"
HGSOC_SHA="9e6501fe01fffcfdbb851019c980ffbf9b4917065cd1918dcdfacc76b5002402"
BALL_URL="https://raw.githubusercontent.com/morrislab/orchard/main/data/BALL.zip"
BALL_SHA="64a7845234398979a2f027329b4fed9f5923d7bdc8b2dd6b00a7e9836c2e99ed"

echo "Downloading HGSOC benchmark archive (Zenodo 15065504, CC BY 4.0)..."
curl -fL "$HGSOC_URL" -o "$OUT_DIR/HGSOC.tar.gz"

echo "Downloading longitudinal pediatric B-ALL archive (morrislab/orchard, MIT)..."
curl -fL "$BALL_URL" -o "$OUT_DIR/BALL.zip"

verify_sha() {
  local file="$1"
  local expected="$2"
  local actual
  if command -v sha256sum >/dev/null 2>&1; then
    actual="$(sha256sum "$file" | awk '{print $1}')"
  else
    actual="$(shasum -a 256 "$file" | awk '{print $1}')"
  fi
  if [ "$actual" != "$expected" ]; then
    echo "SHA-256 mismatch for $file: expected $expected, got $actual" >&2
    exit 1
  fi
  echo "Verified SHA-256 for $file ($actual)"
}

verify_sha "$OUT_DIR/HGSOC.tar.gz" "$HGSOC_SHA"
verify_sha "$OUT_DIR/BALL.zip" "$BALL_SHA"

mkdir -p "$OUT_DIR/extracted/hgsoc" "$OUT_DIR/extracted/ball"
tar -xzf "$OUT_DIR/HGSOC.tar.gz" -C "$OUT_DIR/extracted/hgsoc"

# Unpack nested per-patient/per-mode HGSOC tarballs (p2/p3/p9 x wgs/wgs_t)
for nested in "$OUT_DIR/extracted/hgsoc"/*.tar.gz; do
  [ -e "$nested" ] || continue
  stem="$(basename "$nested" .tar.gz)"
  mkdir -p "$OUT_DIR/extracted/hgsoc/$stem"
  tar -xzf "$nested" -C "$OUT_DIR/extracted/hgsoc/$stem"
done

unzip -oq "$OUT_DIR/BALL.zip" -d "$OUT_DIR/extracted/ball"
echo "Extraction complete in $OUT_DIR/extracted/"
