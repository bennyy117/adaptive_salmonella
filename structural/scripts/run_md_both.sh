#!/bin/bash
source /opt/anaconda3/etc/profile.d/conda.sh && conda activate dhps-md
export KMP_DUPLICATE_LIB_OK=TRUE OPENMM_CPU_THREADS=8 PROD_NS=10
cd /Users/nloan/Downloads/salmonella
echo "=== WT MD start $(date) ==="
python structural/scripts/phase4_md.py wt
echo "=== MUT MD start $(date) ==="
python structural/scripts/phase4_md.py mut
echo "=== BOTH MD DONE $(date) ==="
