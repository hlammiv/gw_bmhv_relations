import sys, os, pickle, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build as B
t=time.time()
tab = pickle.load(open(os.path.join(B.HERE, 'hat.pkl'), 'rb'))
os.makedirs(B.FW, exist_ok=True)
B.hat_include(tab, os.path.join(B.FW, 'hat.h'))
print('hat.h written', len(tab), time.time()-t)
