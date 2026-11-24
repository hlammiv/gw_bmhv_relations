#!/bin/bash
# Referee refL8 (GG3): independent C2 S2 check of trackL8.  ~1.5 min CPU total.
set -e
cd "$(dirname "$0")"
python3 -I moments.py > moments.out            # rank-3 barred moments: identity + Monte-Carlo checks
python3 -I moments_w_check.py > moments_w_check.out   # phat != 0 moments: eta=0 limit + Monte-Carlo
python3 -I run.py                              # subgraphs, GG and GGG (phat = 0), BMHV and NDR -> results.pkl, run.out
python3 -I run_eta.py > /dev/null              # GG at phat != 0, O(eta) -> results_eta.pkl, run_eta.out
python3 -I analysis.py > analysis.out          # all checks
tail -1 analysis.out
