import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, ev
lam=float(sys.argv[1]); th=np.deg2rad(float(sys.argv[2])); typ=sys.argv[3]; d=np.eye(4)[int(sys.argv[4])]
rp=(0.08, 3.2, 6, float(sys.argv[6]) if len(sys.argv)>6 else 0.07, 3.2, 2.8)
for G in [x for x in sys.argv[5].split(',')]:
    ev.SE_H=float(G.split(':')[0]); ev.SE_T=float(G.split(':')[1]); t0=time.time()
    k=lam*np.cos(th)*d; kh2=(lam*np.sin(th))**2
    P = {'I1': k, 'I2': -k, 'e1': ev.PEXT[0], 'e2': ev.PEXT[1], 'e3': ev.PEXT[2]}
    se=sum(ev.F_seq(s,P,ev.EPS,typ,kh2,1.0,rp) for s in ev.sequences() if ev.classify(s)=='SE')*lam**2
    print(f'SE_G={G} hT={rp[3]}: SE={se.imag:+.8e} npts={ev.F_seq.npts} [{time.time()-t0:.0f}s]', flush=True)
