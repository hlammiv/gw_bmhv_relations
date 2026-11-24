#!/bin/bash
# refJ8b: fetch lenore outputs and tabulate local + lenore results.
cd "$(dirname "$0")"
./ref_fetch.sh
python3 -I ref_collect.py out/t_*.json lenore_out/*/out.json > ref_collect.out 2>&1
cat ref_collect.out
