"""Numerical check of the generic S -> S F F interference terms of sffs.py:
sum_spins M_D M_E^* with explicit Dirac spinors at a random phase-space
point with random couplings, compared with FORM.

usage: python3 check_numeric_sffs.py <FORM executable>
"""

import itertools
import os
import subprocess
import sys
import tempfile

import numpy as np

import sffs
from check_numeric import GAM, METRIC, PL, PR, dot, random_point, slash, spinor


def mat(o, ps, cpl, masses):
    if o[0] == 'slash':
        return slash(sum(ps[int(x[1:])] for x in o[1].split('+')))
    if o[0] == 'chi':
        return cpl[o[1]] * PL + cpl[o[2]] * PR
    if o[0] == 'prop':
        k = sum(sg * ps[int(p[1:])] for sg, p in o[1])
        return slash(k) + masses[o[2]] * np.eye(4)
    raise ValueError(o)


def chain_value(chain, ps, ms, spins, cpl, masses):
    bar, ops, unbar, _ = chain
    left = spinor(bar[1], True, ps[bar[0]], ms[bar[0]], spins[bar[0]])
    right = spinor(unbar[1], False, ps[unbar[0]], ms[unbar[0]], spins[unbar[0]])
    M = np.eye(4, dtype=complex)
    for o in ops:
        M = M @ mat(o, ps, cpl, masses)
    return left @ M @ right


def factor_value(f, cpl, kappa, ps):
    if f == '(-1)':
        return -1.
    if f in ('kD', 'kE'):
        return kappa[f]
    if f.startswith('(p'):
        terms = f.strip('()').split('+')
        return sum(dot(ps[int(t[1])], ps[int(t[4])]) for t in terms)
    return cpl[f]


def amplitude(kind, names, kname, mname, ps, ms, spins, cpl, kappa, masses):
    total = 0
    for fac, (ch,) in sffs.diagram_terms(kind, names, kname, mname, 'mu'):
        f = 1.
        for x in fac:
            f *= factor_value(x, cpl, kappa, ps)
        total += f * chain_value(ch, ps, ms, spins, cpl, masses)
    return total


def main():
    form = sys.argv[1]
    rng = np.random.default_rng(5)
    ms = [700., 150., 40., 9.]
    ps = random_point(rng, ms)
    names = ['aL', 'aR', 'bL', 'bR', 'cL', 'cR', 'dL', 'dR']
    cpl = {n: complex(*rng.normal(size=2)) for n in names}
    kappa = {'kD': 1 / 91.**2, 'kE': 1 / 345.**2}
    masses = {'mD': 410., 'mE': 260.}
    env = dict(cpl)
    env.update({n + 'c': np.conj(v) for n, v in cpl.items()})
    env.update({'m%d' % i: ms[i] for i in range(4)})
    env.update({'s12': dot(ps[1] + ps[2], ps[1] + ps[2]), 's13': dot(ps[1] + ps[3], ps[1] + ps[3]),
                's23': dot(ps[2] + ps[3], ps[2] + ps[3])})
    env.update(kappa)
    env.update(masses)
    ok = True
    for kD, kE in itertools.product(sffs.KINDS, repeat=2):
        num = 0
        for spins in itertools.product((0, 1), repeat=4):
            MD = amplitude(kD, ('aL', 'aR', 'bL', 'bR'), 'kD', 'mD', ps, ms, spins, cpl, kappa, masses)
            ME = amplitude(kE, ('cL', 'cR', 'dL', 'dR'), 'kE', 'mE', ps, ms, spins, cpl, kappa, masses)
            num += MD * np.conj(ME)
        num /= 4  # spins of the scalars 0 and 1 are not summed
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, 'f.frm')
            open(f, 'w').write(sffs.form_program(kD, kE))
            out = subprocess.run([form, '-q', f], capture_output=True, text=True, cwd=d, check=True).stdout
        body = ''.join(out.split('F=', 1)[1].split(';', 1)[0].split()).replace('^', '**')
        ana = eval(body, {}, env)
        rel = abs(num - ana) / max(abs(num), 1e-300)
        ok = ok and rel < 1e-10
        print('%s x %s: numeric %+.6e%+.6ei  FORM %+.6e%+.6ei  rel. dev. %.1e %s' % (
            sffs.kind_name(kD), sffs.kind_name(kE), num.real, num.imag, ana.real, ana.imag, rel,
            'ok' if rel < 1e-10 else 'FAIL'))
    print('all ok' if ok else 'FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
