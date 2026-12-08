#!/usr/bin/env bash
# Run from repository root. Override GARD_NP if desired. Archived study used 4.
set -euo pipefail
image=quay.io/biocontainers/hyphy:2.5.100--h74d3ee0_0
for dataset in rsv_a rsv_b; do
  docker run --rm --shm-size=1g -v "$PWD":/data "$image" \
    mpirun --allow-run-as-root --mca btl tcp,self --oversubscribe \
    -np "${GARD_NP:-4}" HYPHYMPI gard \
    --alignment "/data/results/${dataset}_codon_aligned.fasta" \
    --output "/data/results/${dataset}_gard.json" \
    ENV="TOLERATE_NUMERICAL_ERRORS=1;" \
    2>&1 | tee "results/${dataset}_gard_console.log"
done
