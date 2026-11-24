#!/bin/bash
cd "$(dirname "$0")"
for s in L1 L2 SE1 SE2nf R0 R1 R2nf; do python3 -I rjobs.py run $s || echo FAIL $s; done
