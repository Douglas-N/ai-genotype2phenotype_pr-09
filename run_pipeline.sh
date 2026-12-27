#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")"

mkdir -p data/processed results figures benchmarks

echo "=== CPTAC proteogenomics ==="

python src/audit_cptac.py
python src/prepare_cptac.py
python src/analyze_cptac.py
python src/analyze_clinical.py
python src/adjust_cptac.py
python src/model_cptac.py
python src/optimize_cptac.py

echo "=== Pharmacogenomics ==="

python src/audit_depmap.py
python src/prepare_prism.py
python src/analyze_prism.py
python src/adjust_prism.py

echo "=== Single-cell transcriptomics ==="

python src/prepare_singlecell.py
python src/analyze_singlecell.py

echo "=== Molecular biophysics ==="

python src/model_thermodynamics.py

echo "=== Scientific benchmark ==="

python src/build_benchmark.py

echo "=== Data provenance ==="

python src/build_data_manifest.py

echo "Core pipeline completed."
echo "Optional LLM evaluation: python src/evaluate_llm.py"
echo "Validation: python -m pytest -q"
