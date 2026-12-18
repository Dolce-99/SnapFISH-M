#!/bin/bash
# Run SnapFISH-M on the example data and compare the result with example/expected.
# Takes well under a minute and about 0.5 GB of memory.  Usage: bash example/run_example.sh
set -e
cd "$(dirname "$0")/.."

python SnapFISH-M.py \
    --coordir  example/example_coor.txt.gz \
    --anndir   example/example_ann.txt \
    --outdir   example_output \
    --dataname example \
    --step     30000        # resolution of the data in bp (30-kb segments)

python example/check_example.py example_output/example example/expected/example
