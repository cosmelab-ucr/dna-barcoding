#!/bin/bash
# Does IQ-TREE give a byte-identical tree twice with a fixed seed, for 1 and 2 threads? (validation only)
#   hpc/run-in-container.sh bash specs/001-lab10-fall2026-analysis/validation/iqtree_repeat.sh
set -e
d=$(mktemp -d -p .)
for t in 1 2; do
  for run in a b; do
    SECONDS=0; iqtree -s tests/data/tree_example.fasta -pre $d/T$t$run -m MFP -B 1000 -T $t --seed 1 -redo -quiet; echo "T$t run $run: ${SECONDS} s"
  done
  cmp -s $d/T${t}a.treefile $d/T${t}b.treefile && echo "T$t: identical" || echo "T$t: differ"
done
rm -rf "$d"
