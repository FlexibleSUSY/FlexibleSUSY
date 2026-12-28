"""Numerical check of the generic S -> F F V interference terms of sffv.py:
sum over fermion spins and the three polarizations of the massive vector
(explicit polarization vectors, not the polarization sum) of M_D M_E^*, with
explicit Dirac spinors, compared with FORM.

usage: python3 check_numeric_sffv.py <FORM executable>
"""

import itertools
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

import sffv
from check_numeric import GAM, METRIC, PL, PR, dot, random_point, slash, spinor


def polarizations(p, m):
    """three polarization vectors (upper index) of a massive vector with momentum p"""
    E, pv = p[0], p[1:]
    gamma = E / m
    beta = pv / E
    b2 = beta @ beta
    res = []
    for e in np.eye(3):
        # boost the rest-frame vector (0, e) to momentum p
        bp = beta @ e
        t = gamma * bp
        if b2 > 0:
            v = e + (gamma - 1) * bp / b2 * beta
        else:
            v = e
        res.append(np.concatenate([[t], v]).astype(complex))
    return res


def mat(o, ps, cpl, masses, mu):
    if o[0] == 'gam':
        return GAM[mu]
    if o[0] == 'slash':
        return slash(sum(ps[int(x[1:])] for x in o[1].split('+')))
    if o[0] == 'chi':
        return cpl[o[1]] * PL + cpl[o[2]] * PR
    if o[0] == 'prop':
        k = sum(sg * ps[int(p[1:])] for sg, p in o[1])
        return slash(k) + masses[o[2]] * np.eye(4)
    raise ValueError(o)


def factor_value(f, cpl, kappa, ps, mu):
    if f == '(-1)':
        return -1.
    if f in ('kD', 'kE'):
        return kappa[f]
    if f in cpl:
        return cpl[f]
    expr = re.sub(r'p(\d)\(rho\)', lambda m: 'ps[%s][%d]' % (m.group(1), mu), f)
    return eval(expr, {'ps': ps})


def current(kind, names, kname, mname, ps, ms, spins, cpl, kappa, masses):
    """J^mu (upper index) of the diagram"""
    J = np.zeros(4, dtype=complex)
    for mu in range(4):
        for fac, (ch,) in sffv.diagram_terms(kind, names, kname, mname, 'x', ('index', 'rho')):
            f = 1.
            for x in fac:
                f *= factor_value(x, cpl, kappa, ps, mu)
            bar, ops, unbar, _ = ch
            left = spinor(bar[1], True, ps[bar[0]], ms[bar[0]], spins[bar[0]])
            right = spinor(unbar[1], False, ps[unbar[0]], ms[unbar[0]], spins[unbar[0]])
            M = np.eye(4, dtype=complex)
            for o in ops:
                M = M @ mat(o, ps, cpl, masses, mu)
            J[mu] += f * (left @ M @ right)
    return J


def main():
    form = sys.argv[1]
    rng = np.random.default_rng(11)
    ms = [700., 150., 40., 91.2]
    ps = random_point(rng, ms)
    names = ['aL', 'aR', 'bL', 'bR', 'cL', 'cR', 'dL', 'dR']
    cpl = {n: complex(*rng.normal(size=2)) for n in names}
    kappa = {'kD': 1 / 950.**2, 'kE': 1 / 1100.**2}
    masses = {'mD': 410., 'mE': 260.}
    eps = polarizations(ps[3], ms[3])
    env = dict(cpl)
    env.update({n + 'c': np.conj(v) for n, v in cpl.items()})
    env.update({'m%d' % i: ms[i] for i in range(4)})
    env.update({'s12': dot(ps[1] + ps[2], ps[1] + ps[2]), 's13': dot(ps[1] + ps[3], ps[1] + ps[3]),
                's23': dot(ps[2] + ps[3], ps[2] + ps[3])})
    env.update(kappa)
    env.update(masses)
    ok = True
    for kD, kE in itertools.product(sffv.KINDS, repeat=2):
        num = 0
        for s1, s2 in itertools.product((0, 1), repeat=2):
            spins = (0, s1, s2, 0)
            JD = current(kD, ('aL', 'aR', 'bL', 'bR'), 'kD', 'mD', ps, ms, spins, cpl, kappa, masses)
            JE = current(kE, ('cL', 'cR', 'dL', 'dR'), 'kE', 'mE', ps, ms, spins, cpl, kappa, masses)
            for e in eps:
                MD = JD @ METRIC @ np.conj(e)   # J^mu eps*_mu
                ME = JE @ METRIC @ np.conj(e)
                num += MD * np.conj(ME)
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, 'f.frm')
            open(f, 'w').write(sffv.form_program(kD, kE))
            out = subprocess.run([form, '-q', f], capture_output=True, text=True, cwd=d, check=True).stdout
        body = ''.join(out.split('F=', 1)[1].split(';', 1)[0].split()).replace('^', '**')
        ana = eval(body, {}, env)
        rel = abs(num - ana) / max(abs(num), 1e-300)
        ok = ok and rel < 1e-10
        print('%s x %s: numeric %+.6e%+.6ei  FORM %+.6e%+.6ei  rel. dev. %.1e %s' % (
            sffv.kind_name(kD), sffv.kind_name(kE), num.real, num.imag, ana.real, ana.imag, rel,
            'ok' if rel < 1e-10 else 'FAIL'))
    # the polarization vectors themselves
    for a, b in itertools.product(range(3), repeat=2):
        assert abs(eps[a] @ METRIC @ np.conj(eps[b]) + (a == b)) < 1e-12
        assert abs(eps[a] @ METRIC @ ps[3]) < 1e-9
    print('all ok' if ok else 'FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
