#!/bin/bash
cd "$(dirname "$0")"
python3 -I rjobs.py run L3nf || echo FAIL L3nf
