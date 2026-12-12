"""Compares the generic F -> F F F formulas of ffff.py with FeynArts/FormCalc.

The toy model Toy3Body.mod has X0 -> X1 f fbar with four diagrams in all
three pairings: S and Z between (X0 X1) and (f fbar) (pairing 1), and the
charged scalar St in pairing 2 (X0 -> f St^*) and pairing 3 (X0 -> fbar St).
X0 and X1 are Majorana fermions.  The canonical couplings of each diagram are
derived from the Lagrangian of Toy3Body.mod with the rules of ffff.py
(Denner's fermion flow; reversing a chain keeps scalar couplings and maps
vector couplings (L, R) -> (-R, -L)):

  S  (pairing 1):  A = (c, c^*),        B = (y, y^*)
  Z  (pairing 1):  A = (g, -g^*),       B = (gL, gR),      kappa = 1/MZ^2
  St (pairing 2):  [ubar_f A u_X0][ubar_X1 B v_fbar]:  A = (a, b),  B = (b1^*, a1^*)
  St (pairing 3):  physical chain [vbar_X0 (b^*, a^*) v_fbar] reversed to
                   [ubar_fbar A u_X0]: A = (b^*, a^*);  physical chain
                   [ubar_f (a1, b1) v_X1] reversed to [ubar_X1 B v_f]: B = (a1, b1)

usage: python3 check_feynarts.py <form> <sq.m from squared_me.m> <work dir>
       (runs MathKernel once to evaluate the FormCalc result)
"""

import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import ffff  # noqa: E402
from check_numeric import random_point, dot, form_result  # noqa: E402

N_POINTS = 8
KAPPA_ON = True


def diagrams(cp, ms):
    c, y, g, gL, gR, a, b, a1, b1 = (cp[n] for n in ('c', 'y', 'g', 'gL', 'gR', 'a', 'b', 'a1', 'b1'))
    cj = np.conj
    return [
        ((1, 'S'), (c, cj(c), y, cj(y)), ms['MS'], 0.),
        ((1, 'V'), (g, -cj(g), gL, gR), ms['MZ'], 1 / ms['MZ']**2 if KAPPA_ON else 0.),
        ((2, 'S'), (a, b, cj(b1), cj(a1)), ms['MSt'], 0.),
        ((3, 'S'), (cj(b), cj(a), a1, b1), ms['MSt'], 0.),
    ]


def generic_squared(form, cp, ms, ps, cache):
    m = [ms['MX0'], ms['MX1'], ms['MF'], ms['MF']]
    s = {'s12': dot(ps[1] + ps[2], ps[1] + ps[2]),
         's13': dot(ps[1] + ps[3], ps[1] + ps[3]),
         's23': dot(ps[2] + ps[3], ps[2] + ps[3])}
    qsq = {1: s['s23'], 2: s['s13'], 3: s['s12']}
    total = 0
    for kD, cD, MD, kapD in diagrams(cp, ms):
        for kE, cE, ME, kapE in diagrams(cp, ms):
            key = (kD, kE)
            if key not in cache:
                cache[key] = form_result(form, kD, kE)
            env = dict(zip(('aL', 'aR', 'bL', 'bR'), cD))
            env.update(zip(('cL', 'cR', 'dL', 'dR'), cE))
            env.update({n + 'c': np.conj(v) for n, v in list(env.items())})
            env.update({'m%d' % i: m[i] for i in range(4)})
            env.update(s)
            env.update({'kD': kapD, 'kE': kapE})
            num = eval(cache[key], {}, env)
            total += num / ((qsq[kD[0]] - MD**2) * (qsq[kE[0]] - ME**2))
    return total


def mathematica_rules(cp, ms, ps):
    def num(x):
        x = complex(x)
        return '(%r + I*(%r))' % (float(x.real), float(x.imag))
    items = ['"%s" -> %s' % (k, num(v)) for k, v in list(cp.items()) + list(ms.items())]
    for i, p in enumerate(ps):
        items.append('"k%d" -> {%s}' % (i + 1, ', '.join('%r' % float(x) for x in p)))
    return '<|' + ', '.join(items) + '|>'


def main():
    form, sq_file, work = sys.argv[1:4]
    # 'unitary' (default) or 'feynman': GaugeXi = 1, i.e. kappa = 0 (no Goldstone in the toy model)
    gauge = sys.argv[4] if len(sys.argv) > 4 else 'unitary'
    global KAPPA_ON
    KAPPA_ON = gauge == 'unitary'
    rng = np.random.default_rng(7)
    points = []
    for n in range(N_POINTS):
        ms = {'MX0': 400., 'MX1': 150., 'MF': [0.5, 5., 40.][n % 3],
              'MS': 300. + 50 * n, 'MSt': 450. + 30 * n, 'MZ': 91.2}
        cp = {k: complex(*rng.normal(size=2)) for k in ('a', 'b', 'a1', 'b1', 'c', 'y', 'g')}
        cp['gL'], cp['gR'] = rng.normal(size=2)
        # subsets of diagrams switched off, to test single interference terms
        off = [[], ['c', 'y', 'g'], ['a', 'b'], ['a1', 'b1'], ['c', 'g'], ['y', 'gL', 'gR'], [], []][n]
        for k in off:
            cp[k] = 0.
        ps = random_point(rng, [ms['MX0'], ms['MX1'], ms['MF'], ms['MF']])
        points.append((cp, ms, ps))
    pf = os.path.join(work, 'points.m')
    with open(pf, 'w') as f:
        f.write('{' + ',\n'.join(mathematica_rules(*p) for p in points) + '}\n')
    of = os.path.join(work, 'values.txt')
    here = os.path.dirname(os.path.abspath(__file__))
    subprocess.run(['MathKernel', '-noprompt', '-run',
                    ('gaugeXi = 1; ' if not KAPPA_ON else '') +
                    'sqFile = "%s"; pointsFile = "%s"; outFile = "%s"; Get["%s"]; Quit[]' % (
                        sq_file, pf, of, os.path.join(here, 'eval_squared_me.m'))], check=True)
    fc = [complex(*map(float, l.split())) for l in open(of) if l.strip()]
    cache = {}
    ok = True
    for (cp, ms, ps), v in zip(points, fc):
        # FormCalc's unpolarized helicity matrix elements (_Hel = 0) must be
        # multiplied by 2 for each external fermion (FormCalc manual)
        v *= 2**4
        gen = generic_squared(form, cp, ms, ps, cache)
        ratio = gen / v
        good = abs(ratio - 1) < 1e-9
        ok = ok and good
        print('ffff.py %+.10e  FormCalc %+.10e%+.1ei  ratio %.12f%+.1ei %s' % (
            gen.real, v.real, v.imag, ratio.real, ratio.imag, 'ok' if good else 'FAIL'))
    print('all ok' if ok else 'FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
