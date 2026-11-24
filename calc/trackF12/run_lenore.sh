#!/bin/bash
# Track F12 (J1c): the heavy runs, done on lenore as independent single-thread queue jobs (~/contin_gw_remote/jobs/NAME,
# each with a copy of calc/{trackF6na,trackF10,trackF11,refF13,trackF12}/*.py; run.sh does "cd calc/trackF12").
# Job run logs copied back as lenore_<job>.log.  Listed here as the commands each job ran (run them from this directory to reproduce locally; times are one thread).
#   job          command                                                              output
# F12_w1p1   python3 -I w1_z4.py pt 1 1 6 8 10                                        w1_Z4_w1_q1.out
# F12_w1p3   python3 -I w1_z4.py pt 2 1 6 8 10                                        w1_Z4_w2_q1.out
# F12_w1p5   python3 -I w1_z4.py pt 1 2 6 8 10 12                                     w1_Z4_w1_q2.out
# F12_w1sp   python3 -I w1_z4.py spec s1 6 8 10 ; spec s3 6 8 10                      w1_Z4_spec_s1.out, w1_Z4_spec_s3.out
# F12_r1z4a  python3 -I r1_k0_ref.py pt Z4 W 8 1,1 0.5,1 2,1                          r1_Z4_W8a.out
# F12_r1z4b  python3 -I r1_k0_ref.py pt Z4 W 8 1,0.4 1,2 ; pt Z4 W 10 1,2             r1_Z4_W8b.out, r1_Z4_W10_q2.out
# (not run: R at n = 12 for Z4 q = 2, estimated 8-9 h on one lenore core, above the per-job limit;
#  W at (0.5,1) and (1,0.4) was run on the desktop, see run_local.sh, outputs w1_Z4_*_o*.out)
# F12_r1y4   python3 -I r1_k0_ref.py pt Y4 M 8 1,1 2,1 0.5,1.5 ;                      r1_Y4_M8.out
#            spec Z4 W 8 1:-,2,-,- ; spec Z4 W 8 3:0,-,-,-                            r1_Z4_spec_s1.out, r1_Z4_spec_s3.out
# F12_r2b1   python3 -I r2_rays_ref.py B B1 6 0.01 0.003 0.001 --wi                   r2_B1_6.out
cd "$(dirname "$0")"
set -x
python3 -I w1_z4.py pt 1 1 6 8 10 > w1_Z4_w1_q1.out 2>&1
python3 -I w1_z4.py pt 2 1 6 8 10 > w1_Z4_w2_q1.out 2>&1
python3 -I w1_z4.py pt 1 2 6 8 10 12 > w1_Z4_w1_q2.out 2>&1
python3 -I w1_z4.py spec s1 6 8 10 > w1_Z4_spec_s1.out 2>&1
python3 -I w1_z4.py spec s3 6 8 10 > w1_Z4_spec_s3.out 2>&1
python3 -I r1_k0_ref.py pt Z4 W 8 1,1 0.5,1 2,1 > r1_Z4_W8a.out 2>&1
python3 -I r1_k0_ref.py pt Z4 W 8 1,0.4 1,2 > r1_Z4_W8b.out 2>&1
python3 -I r1_k0_ref.py pt Z4 W 10 1,2 > r1_Z4_W10_q2.out 2>&1
python3 -I r1_k0_ref.py pt Y4 M 8 1,1 2,1 0.5,1.5 > r1_Y4_M8.out 2>&1
python3 -I r1_k0_ref.py spec Z4 W 8 1:-,2,-,- > r1_Z4_spec_s1.out 2>&1
python3 -I r1_k0_ref.py spec Z4 W 8 3:0,-,-,- > r1_Z4_spec_s3.out 2>&1
python3 -I r2_rays_ref.py B B1 6 0.01 0.003 0.001 --wi > r2_B1_6.out 2>&1
