cd /home/hlamm/Desktop/Ideas/contin_gw/calc/refM5; ulimit -v 2000000; export OMP_NUM_THREADS=1; nice -n 19 python3 two_loop.py D > run_D.log 2>&1; echo EXIT $? >> run_D.log
