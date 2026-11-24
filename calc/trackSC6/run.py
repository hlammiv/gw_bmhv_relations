"""SC6 job driver: python3 -I run.py FUNC CLS MODE [first last]
  FUNC GG|GGG, CLS YM1|F1|CT1|S2, MODE ndr|bar|taylor; optional graph range (for chunking under the lock).
One FORM/Forcer run per graph, cached in res/FUNC_CLS_MODE_gNN.pkl; when all graphs are present the sum is
written to res_FUNC_CLS_MODE.pkl: {projection: (L, Laurent series in ep)} per graph (Forcer MSbar, Q^2 = 1)."""
import sys, os, pickle, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gen, feyn

func, cls, mode = sys.argv[1:4]
exts = ['E1', 'E2'] if func == 'GG' else ['E1', 'E2', 'E3']
graphs = []
for G, w in gen.generate(exts, cls):
    L, mom, fams = gen.route(G)
    if gen.scaleless(G, mom, fams):
        continue
    graphs.append((G, w))
first, last = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, len(graphs))
os.makedirs(os.path.join(HERE, 'res'), exist_ok=True)
print('%s %s %s: %d graphs (scaleless dropped); running %d..%d' % (func, cls, mode, len(graphs), first, last - 1),
      flush=True)
for gi, (G, w) in enumerate(graphs):
    if not (first <= gi < last):
        continue
    fn = os.path.join(HERE, 'res', '%s_%s_%s_g%02d.pkl' % (func, cls, mode, gi))
    L, mom, fams = gen.route(G)
    desc = 'g%02d w=%s %s | %s' % (gi, w, ','.join(t for t in G.nodes if not t.startswith('E')),
                                   ' '.join('%s%d%d[%s]' % (k, u, v, '+'.join('%s%s' % (c, x) for x, c in sorted(mom[e].items())))
                                            for e, (k, u, v) in enumerate(G.edges)))
    if os.path.exists(fn):
        print('  cached ', desc, flush=True)
        continue
    t0 = time.time()
    tag = '%s_%s_%s_g%02d' % (func, cls, mode, gi)
    gp = feyn.graph_program(func, cls, mode, G, w, tag)
    if gp is None:
        r = {}
        L = L
    else:
        L, prog, names = gp
        out = feyn.run_form(prog, tag)
        r = feyn.parse(out)
    pickle.dump((L, r), open(fn, 'wb'))
    print('  %6.1fs %s' % (time.time() - t0, desc), flush=True)
allres = {}
for gi in range(len(graphs)):
    fn = os.path.join(HERE, 'res', '%s_%s_%s_g%02d.pkl' % (func, cls, mode, gi))
    if not os.path.exists(fn):
        print('incomplete: missing graph', gi)
        sys.exit(0)
    L, r = pickle.load(open(fn, 'rb'))
    for nm, v in r.items():
        allres['g%02d%s' % (gi, nm[1:])] = (L, v)
pickle.dump(allres, open(os.path.join(HERE, 'res_%s_%s_%s.pkl' % (func, cls, mode)), 'wb'))
print('complete')
