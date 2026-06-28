#!/bin/bash
# submit_all.sh — Submit melt-quench jobs to cluster
#
# Usage:
#   bash submit_all.sh                    # all 34 comps, 1 seed each
#   bash submit_all.sh --seeds 3          # all comps, 3 disorder realizations each
#   bash submit_all.sh SiO2 --seeds 5     # single composition, 5 seeds
#   bash submit_all.sh --tier T1_semiconductor --seeds 3

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PYTHON="python"

# Pass all arguments through to run_melt_quench.py
# For SLURM, uncomment the sbatch lines:

# sbatch --job-name="melt-quench" \
#   --output="${SCRIPT_DIR}/slurm-%j.out" \
#   --time=48:00:00 \
#   --ntasks=1 --cpus-per-task=8 --mem=32G --gres=gpu:1 \
#   --wrap="cd ${SCRIPT_DIR} && ${PYTHON} run_melt_quench.py $*"

# Or run directly (for non-SLURM clusters):
cd "${SCRIPT_DIR}" && ${PYTHON} run_melt_quench.py "$@"
