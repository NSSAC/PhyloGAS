#!/bin/bash
#SBATCH -p bii                   # Partition name
#SBATCH -A bii_nssac             # Account
#SBATCH -c 32                    # Number of CPU cores
#SBATCH -t 24:00:00              # Time limit (hh:mm:ss)
#SBATCH -J va_escape_h5n1        # Job name
#SBATCH -o /dev/null             # Redirected below into slurm/logs/
#SBATCH -e /dev/null
#SBATCH --mem=128G

# PhyloGAS end to end for Virginia ESCAPE (`swf64482cd75-status_quo-r14`) painted
# with the concatenated 13,590-nt 8-segment H5N1 genome from FIELD_software:
#
#   sbatch slurm/run_va_escape.sbatch

cd "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
[ -f slurm/prepare_escape_h5n1.sh ] || cd ..
[ -f slurm/prepare_escape_h5n1.sh ] || {
    echo "submit from the PhyloGAS checkout (or its slurm/ folder); job ran in $(pwd)" \
        > "${SLURM_SUBMIT_DIR:-.}/PHYLOGAS_JOB_${SLURM_JOB_ID:-local}_FAILED.txt"; exit 1; }

mkdir -p slurm/logs
exec >"slurm/logs/va_escape_${SLURM_JOB_ID:-local}.out" 2>"slurm/logs/va_escape_${SLURM_JOB_ID:-local}.err"

set -eo pipefail

source /project/biocomplexity/asw3xp/miniconda3/bin/activate
conda activate phylogas_env
export NEXTSTRAIN_HOME="${NEXTSTRAIN_HOME:-/project/biocomplexity/asw3xp/nextstrain}"

set -u

trap 'echo "=== seff ${SLURM_JOB_ID:-} ==="; seff "${SLURM_JOB_ID:-}" 2>/dev/null || true' EXIT

CONFIG="configs/va_escape.yaml"
echo "config: ${CONFIG}   host: $(hostname)   phylogas $(phylogas --version 2>/dev/null)"

# Stage Virginia demographics + rebuild concatenated 13,590-nt H5N1 MSA & donor pools
bash slurm/prepare_escape_h5n1.sh "${CONFIG}"

# Run full pipeline: ingest_abm -> prep_seeds (local_fasta) -> train_entropy ->
# paint_network -> simulate_linelist -> sample_scenarios -> subset_fasta ->
# nextstrain_build (h5n1 generic_augur) -> clock_estimates & truth/mugration/sequence benchmarks
phylogas run --config "${CONFIG}" --cores "${SLURM_CPUS_PER_TASK:-8}" full \
    --rerun-incomplete --keep-going --nolock
