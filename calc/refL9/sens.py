"""refL9 sensitivity: BM's finite transverse S2 GG counterterm (5/6) switched off (REFL9_CTT=0 runs)."""
import os, sys, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import analysis as A
from red import ep

H = os.path.dirname(os.path.abspath(__file__))
r0 = pickle.load(open(os.path.join(H, 'res_ctt0.pkl'), 'rb'))
print('=== sensitivity of the hatted poles to the finite transverse S2 GG counterterm (BM 5/6 -> 0)')
if 'rgcS2_fast' in r0:
    c0 = A.ser(A.rgc_coeffs(r0['rgcS2_fast'])['ch'])
    c1 = A.ser(A.rgc_coeffs(A.res['rgcS2'])['ch'])
    print('  rho-hat G-hat c poles, BM   :', c1[-2], '/ep^2 +', c1[-1], '/ep')
    print('  rho-hat G-hat c poles, T=0  :', c0[-2], '/ep^2 +', c0[-1], '/ep')
    print('  shift of single pole (BM - T0):', sp.factor(c1[-1] - c0[-1]), ' ; local:', not c0[-1].has(A.eta))
if 'gggS2_fast' in r0:
    s0, _ = A.ggg_coeffs(r0['gggS2_fast'])
    s1, _ = A.ggg_coeffs(A.res['gggS2'])
    f0 = A.ser(s0['FA']); f1 = A.ser(s1['FA'])
    print('  M_hh poles, BM  :', sp.factor(f1[-2]/2), '/ep^2 +', sp.factor(f1[-1]/2), '/ep')
    print('  M_hh poles, T=0 :', sp.factor(f0[-2]/2), '/ep^2 +', sp.factor(f0[-1]/2), '/ep')
    print('  shift of single pole (BM - T0):', sp.factor((f1[-1] - f0[-1])/2), ' ; local:', not f0[-1].has(A.eta))
