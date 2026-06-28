#!/bin/bash
# run_parallel.sh — Launch melt-quench jobs across multiple GPUs in parallel.
#
# Usage:
#   bash run_parallel.sh                          # all comps, 1 seed, all GPUs
#   bash run_parallel.sh SiO2 --seeds 5           # single comp, 5 seeds
#   bash run_parallel.sh --gpus 0,1,2,3,4,5,6    # explicit GPUs
#   bash run_parallel.sh --tier T1_semiconductor --seeds 3

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
GPUS="${GPUS:-0,1,2,3,4,5,6}"   # override with e.g. GPUS=0,1,2 bash run_parallel.sh

echo "Launching on GPUs: $GPUS"
echo "Args: $@"

IFS=',' read -ra GPU_ARRAY <<< "$GPUS"
for gpu in "${GPU_ARRAY[@]}"; do
    echo "  GPU $gpu launching..."
    CUDA_VISIBLE_DEVICES=$gpu python "$SCRIPT_DIR/run_melt_quench.py" --gpus "$gpu" "$@" &
done

echo "Waiting for all GPUs to finish..."
wait
echo "All done."
