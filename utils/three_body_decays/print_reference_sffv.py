"""Prints reference values for the S -> F F V tests in
test/test_three_body_decays.cpp, calculated with explicit Dirac spinors and
polarization vectors (check_numeric_sffv.py) for one diagram of each kind:
|M|^2 at three points (without and with widths) and the width from a
Gauss-Legendre integration over the Dalitz plot.

usage: python3 print_reference_sffv.py
"""

import itertools

import numpy as np

from check_numeric import METRIC, dot, random_point
from check_numeric_sffv import current, polarizations
from print_reference_sffs import invariants_to_momenta

MASSES = [700., 150., 40., 91.2]

# (kind, aL, aR, bL, bR, propagator mass, kappa)
DIAGRAMS = [
    ((1, 'F'), 0.4 + 0.2j, -0.3 + 0.1j, 0.2 - 0.5j, 0.1 + 0.3j, 800., 0.),
    ((2, 'F'), -0.2 + 0.6j, 0.5 + 0.2j, 0.3 + 0.1j, -0.4 - 0.2j, 850., 0.),
    ((3, 'S'), 0.7 - 0.2j, 0., 0.3 - 0.2j, -0.1 + 0.4j, 900., 0.),
    ((3, 'V'), 90. + 20.j, 0., 0.2 + 0.1j, 0.6 - 0.3j, 1000., 1 / 1000.**2),
]


def squared(ps, width_ratio):
    s = {1: dot(ps[2] + ps[3], ps[2] + ps[3]), 2: dot(ps[1] + ps[3], ps[1] + ps[3]),
         3: dot(ps[1] + ps[2], ps[1] + ps[2])}
    eps = polarizations(ps[3], MASSES[3])
    total = 0.
    for s1, s2 in itertools.product((0, 1), repeat=2):
        spins = (0, s1, s2, 0)
        J = np.zeros(4, dtype=complex)
        for kind, aL, aR, bL, bR, mass, kappa in DIAGRAMS:
            cpl = {'aL': aL, 'aR': aR, 'bL': bL, 'bR': bR}
            Jd = current(kind, ('aL', 'aR', 'bL', 'bR'), 'kD', 'mD', ps, MASSES, spins, cpl,
                         {'kD': kappa}, {'mD': mass})
            J += Jd / (s[kind[0]] - mass**2 + 1j * mass * width_ratio * mass)
        for e in eps:
            total += abs(J @ METRIC @ np.conj(e))**2
    return total


def width(n):
    m0, m1, m2, m3 = MASSES
    x, w = np.polynomial.legendre.leggauss(n)
    lo, hi = (m2 + m3)**2, (m0 - m1)**2
    total = 0.
    for xi, wi in zip(x, w):
        # s23 = lo + (hi - lo) sin^2(phi) removes the square-root endpoints
        phi = np.pi / 4 * (xi + 1)
        s23 = lo + (hi - lo) * np.sin(phi)**2
        jac = 2 * (hi - lo) * np.sin(phi) * np.cos(phi) * np.pi / 4
        sq = np.sqrt(s23)
        E2 = (s23 - m3**2 + m2**2) / (2 * sq)
        E1 = (m0**2 - s23 - m1**2) / (2 * sq)
        P2, P1 = np.sqrt(E2**2 - m2**2), np.sqrt(E1**2 - m1**2)
        a, b = (E1 + E2)**2 - (P1 + P2)**2, (E1 + E2)**2 - (P1 - P2)**2
        inner = 0.
        for xj, wj in zip(x, w):
            s12 = a + (b - a) * (xj + 1) / 2
            inner += wj * squared(invariants_to_momenta(MASSES, s12, s23), 0.) * (b - a) / 2
        total += wi * inner * jac
    return total / (256 * np.pi**3 * m0**3)


def main():
    for width_ratio in (0., 0.05):
        print('// Gamma/M = %g' % width_ratio)
        rng = np.random.default_rng(3)
        for _ in range(3):
            ps = random_point(rng, MASSES)
            s12 = dot(ps[1] + ps[2], ps[1] + ps[2])
            s23 = dot(ps[2] + ps[3], ps[2] + ps[3])
            print('{%.17g, %.17g, %.17g},' % (s12, s23, squared(ps, width_ratio)))
    print('// width (Gauss-Legendre, n = 48 and 64):')
    print('%.17g' % width(48))
    print('%.17g' % width(64))


if __name__ == '__main__':
    main()
