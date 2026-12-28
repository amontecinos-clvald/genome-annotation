#!/usr/bin/env bash
set -euo pipefail
D=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
OUT=${1:?Usage: run_demo.sh NEW_OUTPUT_DIRECTORY}
bash "$D/scripts/genome-annotation" audit --genome "$D/examples/demo/genome.fasta" --gff "$D/examples/demo/annotation.gff3" --out "$OUT"
python3 "$D/scripts/verify_demo.py" "$OUT"
(cd "$OUT" && sha256sum -c outputs.sha256)
