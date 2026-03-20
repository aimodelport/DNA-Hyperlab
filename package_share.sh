#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")" && pwd)"
OUT_ZIP="$PROJECT_DIR/DNAHyperLab-share.zip"

cd "$PROJECT_DIR"
rm -f "$OUT_ZIP"

zip -r "$OUT_ZIP" \
  index.html styles.css web_app.js README.md DEPLOY_LINKEDIN.md \
  dna_analyzer.py dna_3d_model.py requirements.txt dna_helix.png \
  .gitignore

echo "Created: $OUT_ZIP"
