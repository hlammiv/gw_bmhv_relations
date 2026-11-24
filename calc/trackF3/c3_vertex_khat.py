"""C3: theory-B zero-mode vertex Lambda^mu_00(p', p; khat_e) at khat_e != 0, general xi.  Units i e^2 (4pi)^(-2-n/2).
Lambda = Lambda_F - (1-xi) Lambda_G.  kk = khat_e^2/(2 omega);  tree vertex <0|gamma^mu E(khat_e)|0> = gamma^mu e^{-kk/2}.

 (A) UV residue (tf3_uv): residue of 1/n = -2 h0(0).  Claim tested: h0_F = h0_G = e^{-kk/2} gamma^mu exactly
     (pure gamma^mu, no p, p', omega dependence), so  Res Lambda = -2 xi e^{-kk/2} gamma^mu = delta Z_2 x tree(khat_e).
     Also the local 'n x 1/n' parts -2 h1, and the external transverse-polarization probe khat_e.Lambda^a (no pole).
 (B) D~(n) = Lambda(n; kk) - e^{-kk/2} Lambda(n; 0), integrated pointwise on one grid (convergent for -2 < n < 2):
     finite and continuous through n = 0 (two-sided), grid stable.  D~(0) is the khat_e-dependent finite remainder.
     Its small-kk behaviour (D~(0) -> 0 as kk -> 0) is what makes the folded exchange 4D-local at O(n^0).
 (C) khat_e = 0: Lambda(n; 0, omega) - Lambda(n; 0, omega -> 0) = O(n) (D(0) = 0, both F and G parts);
     reproduces the referee's r4 slopes D'(0) of the Feynman projection P1 = sum_mu tr(gamma_mu Lambda^mu)/4.
Six structures: gamma^mu, p^mu pslash, p^mu p'slash, p'^mu pslash, p'^mu p'slash, p'slash gamma^mu pslash (times P_R).
"""
import sys, os, warnings, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings('ignore')
import numpy as np
import tf3_vertex as V, tf3_integrate as Ig, tf3_uv as U, tf3_dirac as Dd
from tf2_common import GAM

ok = True
def check(name, good):
    global ok
    ok &= bool(good); print(f"   {name}: {'OK' if good else 'FAIL'}", flush=True)
def fmt(c): return '[' + ' '.join(f'{x:+.6f}' for x in np.real(c)) + ']'

def kin(p2, pp2, pdp):
    p = np.array([0, 0, 0, np.sqrt(p2)]); a = pdp / np.sqrt(p2); b = np.sqrt(pp2 - a * a)
    return p, np.array([0, b * 0.6, b * 0.8, a])
def par(w, kk, n): return dict(w=w, kk=kk, n=n, YR=1, YL=1, YLR=1)

KINS = [(1.0, 1.3, 0.8), (1.0, 2.0, 0.3)]
TM = V.vertex_terms('mu', charges=False)
TK = V.vertex_terms('khat', charges=False)

print("(A) UV residue and local n x 1/n terms (h_j at rho -> 0)")
for kv in KINS:
    p, pp = kin(*kv); pr = Dd.Projector(p, pp)
    N = V.Numeric(TM, p, pp, 'vertex'); Nk = V.Numeric(TK, p, pp, 'vertex')
    for w in (1.0, 5.0):
        for kk in (0.0, 0.5, 2.0):
            out, spr = U.vertex_uv(N, [(1, par(w, kk, 0))])
            e = np.exp(-kk / 2); ref = np.array([e, 0, 0, 0, 0, 0])
            c = {k: pr(out[k])[0] for k in out}
            good = all(np.max(np.abs(c[k] - ref)) < 2e-5 for k in ('F0', 'G0')) and spr < 2e-5
            print(f"   kin {kv} w={w} kk={kk}: h0_F/e^-kk/2 = {fmt(c['F0']/e)}  h0_G/e^-kk/2 = {fmt(c['G0']/e)}")
            print(f"        h1_F/e^-kk/2 = {fmt(c['F1']/e)}  h1_G/e^-kk/2 = {fmt(c['G1']/e)}  (spread {spr:.1e})")
            check("residue = -2 xi e^{-kk/2} gamma^mu (F and G)", good)
            check("local n x 1/n: h1_F = e^{-kk/2}, h1_G = (5/12) e^{-kk/2}, pure gamma^mu",
                  np.max(np.abs(c['F1'] - ref)) < 2e-5 and np.max(np.abs(c['G1'] - 5 / 12 * ref)) < 2e-5)
            ok_k = U.vertex_uv(Nk, [(1, par(w, kk, 0))])[0]
            m0 = max(np.max(np.abs(ok_k[k][0])) for k in ('F0', 'G0')); m1 = max(np.max(np.abs(ok_k[k][0])) for k in ('F1', 'G1'))
            print(f"        khat_e.Lambda^a: max|h0| = {m0:.1e}, max|h1| = {m1:.1e}")
            check("khat_e.Lambda^a has no pole and no n x 1/n term", m0 < 1e-6 and m1 < 1e-6)

print("\n(B) D~(n) = Lambda(n; kk) - e^{-kk/2} Lambda(n; 0): finite and continuous through n = 0")
GRID = dict(vlo=-30, vhi=25)
FINE = dict(vlo=-45, vhi=32, width=1.5, m=10)
results = {}
for kv, w, kk, grids in ((KINS[0], 1.0, 1.0, (GRID, FINE)), (KINS[0], 5.0, 2.0, (GRID,)), (KINS[1], 1.0, 0.5, (GRID,)),
                         (KINS[1], 0.3, 2.0, (GRID,))):
    p, pp = kin(*kv); pr = Dd.Projector(p, pp); N = V.Numeric(TM, p, pp, 'vertex')
    for gi, grid in enumerate(grids):
        rows = []
        for n in (-0.1, 0.0, 0.1):
            F, G = Ig.vertex_integrate(N, [(1, par(w, kk, n)), (-np.exp(-kk / 2), par(w, 0.0, n))], **grid)
            rows.append((pr(F)[0].real, pr(G)[0].real))
        tag = 'fine grid' if gi else 'grid'
        print(f"   kin {kv} w={w} kk={kk} ({tag}):")
        for n, (cF, cG) in zip((-0.1, 0.0, 0.1), rows):
            print(f"      n={n:+.2f}  D~_F = {fmt(cF)}   D~_G = {fmt(cG)}")
        # continuity: second difference small compared with first difference (no 1/n)
        sec = max(np.max(np.abs(rows[0][i] + rows[2][i] - 2 * rows[1][i])) for i in (0, 1))
        fst = max(np.max(np.abs(rows[2][i] - rows[0][i])) for i in (0, 1))
        check(f"smooth in n (|2nd diff| = {sec:.1e} vs |1st diff| = {fst:.1e}; a pole would give 2nd diff ~ 20 x residue)", sec < 0.01)
        results[(kv, w, kk, gi)] = rows[1]
    if len(grids) > 1:
        d = max(np.max(np.abs(results[(kv, w, kk, 0)][i] - results[(kv, w, kk, 1)][i])) for i in (0, 1))
        check(f"grid independence of D~(0) (max dev {d:.1e})", d < 2e-5)

print("   small kk: D~(0)/kk (kin 1, w = 1)")
p, pp = kin(*KINS[0]); pr = Dd.Projector(p, pp); N = V.Numeric(TM, p, pp, 'vertex')
sm = []
for kk in (0.02, 0.08):
    F, G = Ig.vertex_integrate(N, [(1, par(1.0, kk, 0.0)), (-np.exp(-kk / 2), par(1.0, 0.0, 0.0))], **GRID)
    sm.append((pr(F)[0].real / kk, pr(G)[0].real / kk))
    print(f"      kk={kk}: D~_F/kk = {fmt(sm[-1][0])}  D~_G/kk = {fmt(sm[-1][1])}")
check("D~(0) = O(kk) (ratio stable between kk = 0.02 and 0.08 to 10%)",
      all(np.max(np.abs(sm[0][i] - sm[1][i])) < 0.1 * np.max(np.abs(sm[0][i])) + 1e-4 for i in (0, 1)))

print("\n(C) khat_e = 0: defect minus DR is O(n); Feynman P1 slopes vs refF4/r4")
R4 = {(1.0, (1.0, 1.3, 0.8)): -1.452572, (1.0, (1.0, 2.0, 0.3)): -0.555965, (5.0, (1.0, 1.3, 0.8)): -3.501136, (5.0, (1.0, 2.0, 0.3)): -2.652504}
WDR = 1e-9
for (w, kv), ref in R4.items():
    p, pp = kin(*kv); pr = Dd.Projector(p, pp); N = V.Numeric(TM, p, pp, 'vertex')
    vals = {}
    for n in (-0.02, 0.0, 0.02):
        F, G = Ig.vertex_integrate(N, [(1, par(w, 0.0, n)), (-1, par(WDR, 0.0, n))], **GRID)
        vals[n] = (F, G)
    P1 = lambda M: sum(np.trace(GAM[m] @ M[m]) for m in range(4)).real / 4
    d0 = max(np.max(np.abs(pr(vals[0.0][i])[0])) for i in (0, 1))
    slopeF = (P1(vals[0.02][0]) - P1(vals[-0.02][0])) / 0.04
    slopeG = (pr(vals[0.02][1])[0].real - pr(vals[-0.02][1])[0].real) / 0.04
    print(f"   w={w} kin {kv}: max|D(0)| (F, G, all structures) = {d0:.1e};  D_F'(0)[P1] = {slopeF:+.6f} (r4: {ref:+.6f});"
          f"  D_G'(0) structures = {fmt(slopeG)}")
    check("D(0) = 0 and r4 slope reproduced (5e-4)", d0 < 1e-6 and abs(slopeF - ref) < 5e-4)

print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)
