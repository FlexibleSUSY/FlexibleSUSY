"""Numerical check of the generic F -> F F F interference terms.

Evaluates sum_spins M_D M_E^* with explicit Dirac spinors (v = C ubar^T) at a
random phase-space point with random complex couplings and compares it with
the expressions from FORM.  Also checks the identities used to bring the
diagrams into canonical form.

usage: python3 check_numeric.py <FORM executable>
"""

import itertools
import subprocess
import sys
import tempfile
import os

import numpy as np

import ffff

I2 = np.eye(2)
SIG = [np.array([[0, 1], [1, 0]], dtype=complex),
       np.array([[0, -1j], [1j, 0]], dtype=complex),
       np.array([[1, 0], [0, -1]], dtype=complex)]
Z2 = np.zeros((2, 2))
G0 = np.block([[I2, Z2], [Z2, -I2]]).astype(complex)
GI = [np.block([[Z2, s], [-s, Z2]]) for s in SIG]
GAM = [G0] + GI                     # gamma^mu
G5 = 1j * G0 @ GI[0] @ GI[1] @ GI[2]
PL = (np.eye(4) - G5) / 2
PR = (np.eye(4) + G5) / 2
CC = 1j * GI[1] @ G0                # charge conjugation C = i gamma^2 gamma^0
METRIC = np.diag([1., -1., -1., -1.])


def slash(p):
    return sum(METRIC[m, m] * p[m] * GAM[m] for m in range(4))


def dot(p, q):
    return p[0] * q[0] - p[1:] @ q[1:]


def u_spinor(p, m, s):
    E = p[0]
    chi = np.array([1, 0], dtype=complex) if s == 0 else np.array([0, 1], dtype=complex)
    sp = sum(p[i + 1] * SIG[i] for i in range(3))
    return np.concatenate([np.sqrt(E + m) * chi, sp @ chi / np.sqrt(E + m)])


def ubar(u):
    return u.conj() @ G0


def v_spinor(p, m, s):
    """v = C ubar^T"""
    return CC @ ubar(u_spinor(p, m, s))


def spinor(kind, barred, p, m, s):
    sp = u_spinor(p, m, s) if kind == 'u' else v_spinor(p, m, s)
    return ubar(sp) if barred else sp


def random_point(rng, masses):
    m0, m1, m2, m3 = masses
    # two-step decay in the rest frame of particle 0
    while True:
        m23 = rng.uniform(m2 + m3, m0 - m1)
        if m23 > m2 + m3:
            break

    def two_body(M, ma, mb):
        pa = np.sqrt((M**2 - (ma + mb)**2) * (M**2 - (ma - mb)**2)) / (2 * M)
        c = rng.uniform(-1, 1)
        ph = rng.uniform(0, 2 * np.pi)
        n = np.array([np.sqrt(1 - c**2) * np.cos(ph), np.sqrt(1 - c**2) * np.sin(ph), c])
        return (np.concatenate([[np.sqrt(pa**2 + ma**2)], pa * n]),
                np.concatenate([[np.sqrt(pa**2 + mb**2)], -pa * n]))

    p1, p23 = two_body(m0, m1, m23)
    q2, q3 = two_body(m23, m2, m3)
    # boost q2, q3 from the rest frame of 23 to the frame of 0
    E, pv = p23[0], p23[1:]
    beta = pv / E
    b2 = beta @ beta
    gam = 1 / np.sqrt(1 - b2)

    def boost(q):
        bp = beta @ q[1:]
        e = gam * (q[0] + bp)
        v = q[1:] + ((gam - 1) * bp / b2 + gam * q[0]) * beta
        return np.concatenate([[e], v])

    p0 = np.array([m0, 0, 0, 0.])
    return [p0, p1, boost(q2), boost(q3)]


def chain_value(chain, ps, ms, spins, cpl, index):
    """value of a chain; 'gam' with a free index gives a vector (4 components,
    upper index)"""
    bar, ops, unbar, _ = chain
    left = spinor(bar[1], True, ps[bar[0]], ms[bar[0]], spins[bar[0]])
    right = spinor(unbar[1], False, ps[unbar[0]], ms[unbar[0]], spins[unbar[0]])

    def mat(o):
        if o[0] == 'slash':
            q = sum(ps[int(x[1:])] for x in o[1].split('+'))
            return slash(q)
        if o[0] == 'chi':
            return cpl[o[1]] * PL + cpl[o[2]] * PR
        raise ValueError(o)

    if any(o[0] == 'gam' for o in ops):
        res = np.zeros(4, dtype=complex)
        for mu in range(4):
            M = np.eye(4, dtype=complex)
            for o in ops:
                M = M @ (GAM[mu] if o[0] == 'gam' else mat(o))
            res[mu] = left @ M @ right
        return res
    M = np.eye(4, dtype=complex)
    for o in ops:
        M = M @ mat(o)
    return left @ M @ right


def amplitude(kind, ps, ms, spins, cpl, names, kappa):
    """M_D without denominator, from ffff.diagram_terms"""
    total = 0
    for fac, (A, B) in ffff.diagram_terms(kind, names, 'k', 'mu'):
        f = 1.
        for x in fac:
            f *= -1 if x == '(-1)' else kappa
        a = chain_value(A, ps, ms, spins, cpl, 'mu')
        b = chain_value(B, ps, ms, spins, cpl, 'mu')
        if np.ndim(a) == 1:
            total += f * a @ METRIC @ b
        else:
            total += f * a * b
    return total


def numeric_interference(kD, kE, ps, ms, cpl, kapD, kapE):
    res = 0
    for spins in itertools.product((0, 1), repeat=4):
        MD = amplitude(kD, ps, ms, spins, cpl, ('aL', 'aR', 'bL', 'bR'), kapD)
        ME = amplitude(kE, ps, ms, spins, cpl, ('cL', 'cR', 'dL', 'dR'), kapE)
        res += MD * np.conj(ME)
    return res


def form_result(form, kD, kE):
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, 'f.frm')
        with open(f, 'w') as fh:
            fh.write(ffff.form_program(kD, kE))
        out = subprocess.run([form, '-q', f], capture_output=True, text=True,
                             cwd=d, check=True).stdout
    body = out.split('F=', 1)[1].split(';', 1)[0]
    return ''.join(body.split()).replace('^', '**')


def check_identities(rng, ms, ps):
    """reversal identity and completeness relations"""
    err = 0
    a, b = rng.normal(size=2) + 1j * rng.normal(size=2)
    G = a * PL + b * PR
    Gv = GAM[1] @ (a * PL + b * PR)
    Gv_prime = -GAM[1] @ (a * PR + b * PL)
    for s1, s2 in itertools.product((0, 1), repeat=2):
        x, y = 1, 2
        lhs = ubar(u_spinor(ps[x], ms[x], s1)) @ G @ v_spinor(ps[y], ms[y], s2)
        rhs = -ubar(u_spinor(ps[y], ms[y], s2)) @ G @ v_spinor(ps[x], ms[x], s1)
        err = max(err, abs(lhs - rhs))
        lhs = ubar(u_spinor(ps[x], ms[x], s1)) @ Gv @ v_spinor(ps[y], ms[y], s2)
        rhs = -ubar(u_spinor(ps[y], ms[y], s2)) @ Gv_prime @ v_spinor(ps[x], ms[x], s1)
        err = max(err, abs(lhs - rhs))
        lhs = ubar(u_spinor(ps[x], ms[x], s1)) @ Gv @ u_spinor(ps[0], ms[0], s2)
        vb = ubar(v_spinor(ps[0], ms[0], s2))
        rhs = -vb @ Gv_prime @ v_spinor(ps[x], ms[x], s1)
        err = max(err, abs(lhs - rhs))
    for i in range(4):
        su = sum(np.outer(u_spinor(ps[i], ms[i], s), ubar(u_spinor(ps[i], ms[i], s))) for s in (0, 1))
        sv = sum(np.outer(v_spinor(ps[i], ms[i], s), ubar(v_spinor(ps[i], ms[i], s))) for s in (0, 1))
        err = max(err, np.abs(su - slash(ps[i]) - ms[i] * np.eye(4)).max())
        err = max(err, np.abs(sv - slash(ps[i]) + ms[i] * np.eye(4)).max())
    return err


def main():
    form = sys.argv[1]
    rng = np.random.default_rng(1)
    ms = [500., 120., 30., 7.]
    ps = random_point(rng, ms)
    assert np.allclose(ps[0], ps[1] + ps[2] + ps[3])
    err = check_identities(rng, ms, ps)
    print('identities: max deviation %.2e' % err)
    ok = err < 1e-9 * ms[0]
    names = ['aL', 'aR', 'bL', 'bR', 'cL', 'cR', 'dL', 'dR']
    cpl = {n: complex(*rng.normal(size=2)) for n in names}
    kapD, kapE = 1 / 91.**2, 1 / 345.**2
    env = dict(cpl)
    env.update({n + 'c': np.conj(v) for n, v in cpl.items()})
    env.update({'m%d' % i: ms[i] for i in range(4)})
    env.update({'s12': dot(ps[1] + ps[2], ps[1] + ps[2]),
                's13': dot(ps[1] + ps[3], ps[1] + ps[3]),
                's23': dot(ps[2] + ps[3], ps[2] + ps[3]),
                'kD': kapD, 'kE': kapE})
    for kD, kE in itertools.product(ffff.KINDS, repeat=2):
        num = numeric_interference(kD, kE, ps, ms, cpl, kapD, kapE)
        ana = eval(form_result(form, kD, kE), {}, env)
        rel = abs(num - ana) / max(abs(num), 1e-300)
        flag = 'ok' if rel < 1e-10 else 'FAIL'
        ok = ok and rel < 1e-10
        print('%s x %s: numeric %+.6e%+.6ei  FORM %+.6e%+.6ei  rel. dev. %.1e %s' % (
            ffff.kind_name(kD), ffff.kind_name(kE), num.real, num.imag, ana.real, ana.imag, rel, flag))
    print('all ok' if ok else 'FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
