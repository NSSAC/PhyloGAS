#!/bin/bash
# Stage and verify every input needed for the Virginia ESCAPE + concatenated
# 13,590-nt H5N1 full-state test (`configs/va_escape.yaml`).
#
# Called automatically at the top of `slurm/run_va_escape.sbatch`, or run manually:
#
#   bash slurm/prepare_escape_h5n1.sh
#
# Safe and idempotent to re-run: existing population tables and up-to-date
# reconstructed H5N1 FASTAs are reused without touching timestamps.
set -eo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

CFG="${1:-configs/va_escape.yaml}"
FIELD_REPO="${FIELD_REPO:-/project/bii_nssac/people/asw3xp/FIELD_software}"
AUSPICE_JSON="${AUSPICE_JSON:-${FIELD_REPO}/phylogenetics/intermediate_data/avian-flu_h5n1-cattle-outbreak_genome_2026_01_07.json.gz}"
H5N1_DIR="data/h5n1_concat"

[ -f "$CFG" ] || { echo "ERROR: missing config $CFG"; exit 1; }

echo "=== [va_escape] 1. Checking pyarrow for ESCAPE Parquet ingestion ==="
python3 -c "import pyarrow" 2>/dev/null || {
    echo "ERROR: pyarrow is not installed in the active environment ($(which python3))."
    echo "Install it once with:  pip install 'pyarrow>=10.0'"
    exit 1
}
echo "  pyarrow OK"

echo "=== [va_escape] 2. Ensuring Virginia synthetic population demographics exist ==="
phylogas fetch-data --config "$CFG" --states va

echo "=== [va_escape] 3. Rebuilding concatenated 13,590-nt H5N1 MSA & donor pools from FIELD Auspice JSON ==="
if [ ! -f "$AUSPICE_JSON" ]; then
    echo "ERROR: FIELD Auspice JSON not found at: $AUSPICE_JSON"
    echo "Override FIELD_REPO=/path/to/FIELD_software or AUSPICE_JSON=/path/to/json.gz"
    exit 1
fi
phylogas extract-auspice-msa \
    --auspice-json "$AUSPICE_JSON" \
    --outdir "$H5N1_DIR" \
    --prefix h5n1_concat \
    --reference-id "H5N1/cattle_outbreak_root/2024" \
    --max-ambiguous 0.05

echo "=== [va_escape] 4. Validating configuration ==="
phylogas validate-config --config "$CFG"
