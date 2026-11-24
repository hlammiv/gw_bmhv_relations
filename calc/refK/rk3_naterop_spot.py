"""Referee, part A/B: Naterop-Stoffer delta^chi (2310.13051 ancillary file), own parser, symbolic N.
The file is read as text only (python -I recommended); nothing from papers/ is executed.

First-principles predictions use ONLY: (i) the HV same-line flip found in rk2 (finite part  -2 x colour  per
chiral vector current, -4 x colour per chiral density; colour = C_F for a singlet bilinear, -1/(2N) for an
octet bilinear), (ii) 4D Fierz identities for anticommuting fields
     (1 gP_L 2)(3 gP_L 4) = +(1 gP_L 4)(3 gP_L 2),   (1 P_R 2)(3 P_L 4) = -1/2 (1 gP_L 4)(3 gP_R 2),
(iii) colour:  crossed singlet = V1/N + 2 V8 ;  T^A(x)T^A crossed = (1/2 - 1/(2N^2)) V1 - (1/N) V8,
(iv) the counterterm cancels the loop:  delta^chi(L_t) = - (coefficient of O_t in the flipped <O_s>).
"""
import re, sys
import sympy as sp
PATH = '../../papers/2310.13051_Naterop/src/anc/counterterms/finiteCountertermsSymmetryBreakSingleInsertions.txt'
txt = re.sub(r'\s+', ' ', open(PATH).read())
parts = re.split(r'(?=\\\[Delta\]\\\[Chi\]\[)', txt)
rules = {}
for p in parts:
    mm = re.match(r'\\\[Delta\]\\\[Chi\]\[([^\[\]]+(?:\\\[[A-Za-z]+\])?[A-Za-z0-9]*)\[fm', p)
    if mm: rules[mm.group(1)] = p.split('->', 1)[1].strip().rstrip(',}').strip()
N, CF, g, e, Pi = sp.symbols('Nc CF g e Pi')
def coeff(target, source):
    """sum of g^2 coefficients (units g^2/16 pi^2) of the terms of delta^chi[target] carrying FFA[source]"""
    body = rules[target]
    # split top-level terms: each term is  [sign] (numerator)/(denominator)  or  -1/8*(...)/(...)
    terms = re.split(r' (?=[+-] )', ' + ' + body if not body.startswith('-') else ' ' + body.replace('-', '- ', 1))
    tot = sp.Integer(0)
    for t in terms:
        t = t.strip()
        if not t or ('FFA[' + source + ']') not in t: continue
        s = re.sub(r'\*?\s*FCHN\[\{FF[AB]\[.*?\]\}, fm\d, fm\d\]', '*1', t)
        s = s.replace('^', '**').replace('q[d]', 'qd').replace('q[u]', 'qu')
        s = re.sub(r'^\+\s*', '', s); s = re.sub(r'^-\s*', '-', s)
        s = s.replace('(*1', '(1')
        # whitelist before handing the string to sympify (the file is untrusted data)
        assert re.fullmatch(r'[0-9A-Za-z*/()+\- ]*', s) and set(re.findall(r'[A-Za-z]+', s)) <= {'CF', 'g', 'Nc', 'Pi', 'e', 'qd', 'qu'}, s
        val = sp.sympify(s, locals={'Nc': N, 'CF': CF, 'g': g, 'e': e, 'Pi': Pi})
        tot += val
    tot = sp.expand(tot).coeff(g, 2) * 16 * Pi**2
    return sp.simplify(tot.subs(CF, (N**2 - 1) / (2 * N)))
cf = (N**2 - 1) / (2 * N)
pred = [   # (target, source, prediction, derivation)
 ('LV1LLud', 'LV1LRud', 2 * cf, "flip d current R->L of a singlet current: loop -2 C_F"),
 ('LV1LLud', 'LV1LRuddu', 2 * cf / N, "flip (-2 C_F), Fierz LL (+), crossed singlet -> V1/N"),
 ('LV8LLud', 'LV1LRuddu', 4 * cf, "same, crossed singlet -> 2 V8"),
 ('LV1LLud', 'LV8LRuddu', -(N**2 - 1) / (2 * N**3), "flip -2(-1/2N) = 1/N, T(x)T crossed -> (1/2 - 1/2N^2) V1"),
 ('LV8LLud', 'LV8LRuddu', 1 / N**2, "flip 1/N, T(x)T crossed -> -(1/N) V8"),
 ('LV8LLud', 'LV8LRud', -1 / N, "flip of an octet current: loop -2(-1/2N) = +1/N"),
 ('LV1LRud', 'LS1RRuddu', -2 * cf / N, "flip density -4 C_F, Fierz -1/2, crossed singlet -> V1/N"),
 ('LV8LRud', 'LS1RRuddu', -4 * cf, "same -> 2 V8"),
 ('LV8LRuddu', 'LS8RRud', -1 / N**2, "flip -4(-1/2N) = 2/N, Fierz -1/2, T(x)T crossed -> -(1/N) V8"),
 ('LV1LRuddu', 'LS8RRud', (N**2 - 1) / (2 * N**3), "flip 2/N, Fierz -1/2, T(x)T crossed -> (1/2 - 1/2N^2) V1"),
 ('LVLL\\[Nu]edu', 'LVLR\\[Nu]edu', 2 * cf, "semileptonic vector: -2 C_F"),
 ('LSRR\\[Nu]edu', 'LSRL\\[Nu]edu', 4 * cf, "semileptonic scalar: -4 C_F"),
]
bad = 0
print("Naterop-Stoffer delta^chi, g^2 part, units a_s; symbolic N (file) vs referee first-principles prediction")
for t, s, p, why in pred:
    c = coeff(t, s); ok = sp.simplify(c - p) == 0; bad += not ok
    print(f"   delta^chi({t:14s}) <- {s:14s}: file {str(sp.factor(c)):28s} referee {str(sp.factor(sp.simplify(p))):28s} {'agree' if ok else 'DIFFER'}   [{why}]")
print(f"   {len(pred) - bad} of {len(pred)} agree for all N")
# count of non-zero QCD coefficients for the ten ud-type targets, and diagonal terms anywhere in the file
targets = ['LV1LLud', 'LV8LLud', 'LV1RRud', 'LV8RRud', 'LV1LRud', 'LV8LRud', 'LV1LRdu', 'LV8LRdu', 'LV1LRuddu', 'LV8LRuddu']
cnt = 0
for t in targets:
    srcs = sorted(set(re.findall(r'FFA\[([^\]]+)\]', rules[t])))
    nz = [s for s in srcs if coeff(t, s) != 0]
    cnt += len(nz)
print("   non-zero g^2 coefficients for the ten ud-type vector targets:", cnt, " (author: 56)")
diag = [t for t in rules if ('FFA[' + t + ']') in rules[t]]
print("   rules in the whole file with a diagonal term (L_t <- L_t):", diag if diag else "none", f" [{len(rules)} rules]")
print("   tensor semileptonic rule:", rules.get('LTRR\\[Nu]edu'))
