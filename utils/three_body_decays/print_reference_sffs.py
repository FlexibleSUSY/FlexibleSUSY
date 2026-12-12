"""Prints reference values for the S -> S F F tests in
test/test_three_body_decays.cpp, calculated with explicit Dirac spinors
(check_numeric_sffs.py) for one diagram of each kind: |M|^2 at three points
(without and with widths) and the width from a Gauss-Legendre integration
over the Dalitz plot.

usage: python3 print_reference_sffs.py
"""

import itertools

import numpy as np

import sffs
from check_numeric import dot, random_point
from check_numeric_sffs import chain_value, factor_value

MASSES = [700., 150., 40., 9.]

# (kind, aL, aR, bL, bR, propagator mass, kappa)
DIAGRAMS = [
    ((1, 'S'), 0.8 + 0.3j, 0., 0.3 - 0.2j, -0.1 + 0.4j, 900., 0.),
    ((1, 'V'), 0.5 - 0.1j, 0., 0.2 + 0.1j, 0.6 - 0.3j, 1000., 1 / 1000.**2),
    ((2, 'F'), 0.4 + 0.2j, -0.3 + 0.1j, 0.2 - 0.5j, 0.1 + 0.3j, 800., 0.),
    ((3, 'F'), -0.2 + 0.6j, 0.5 + 0.2j, 0.3 + 0.1j, -0.4 - 0.2j, 850., 0.),
]


def invariants_to_momenta(m, s12, s23):
    """momenta in the rest frame of 0 for given s12, s23 (one orientation)"""
    m0, m1, m2, m3 = m
    s13 = m0**2 + m1**2 + m2**2 + m3**2 - s12 - s23
    E1 = (m0**2 + m1**2 - s23) / (2 * m0)
    E2 = (m0**2 + m2**2 - s13) / (2 * m0)
    E3 = m0 - E1 - E2
    P1 = np.sqrt(max(E1**2 - m1**2, 0.))
    P2 = np.sqrt(max(E2**2 - m2**2, 0.))
    P3 = np.sqrt(max(E3**2 - m3**2, 0.))
    # angle between 1 and 2 from p3^2 = (p0 - p1 - p2)^2
    c12 = (P3**2 - P1**2 - P2**2) / (2 * P1 * P2) if P1 > 0 and P2 > 0 else 1.
    c12 = min(1., max(-1., c12))
    p1 = np.array([E1, 0, 0, P1])
    p2 = np.array([E2, P2 * np.sqrt(1 - c12**2), 0, P2 * c12])
    p3 = np.array([m0, 0, 0, 0]) - p1 - p2
    return [np.array([m0, 0, 0, 0.]), p1, p2, p3]


def squared(ps, width_ratio):
    s = {1: dot(ps[2] + ps[3], ps[2] + ps[3]), 2: dot(ps[1] + ps[3], ps[1] + ps[3]),
         3: dot(ps[1] + ps[2], ps[1] + ps[2])}
    total = 0.
    for s2, s3 in itertools.product((0, 1), repeat=2):
        spins = (0, 0, s2, s3)
        M = 0
        for kind, aL, aR, bL, bR, mass, kappa in DIAGRAMS:
            cpl = {'aL': aL, 'aR': aR, 'bL': bL, 'bR': bR}
            amp = 0
            for fac, (ch,) in sffs.diagram_terms(kind, ('aL', 'aR', 'bL', 'bR'), 'kD', 'mD', 'mu'):
                f = 1.
                for x in fac:
                    f *= factor_value(x, cpl, {'kD': kappa}, ps)
                amp += f * chain_value(ch, ps, MASSES, spins, cpl, {'mD': mass})
            M += amp / (s[kind[0]] - mass**2 + 1j * mass * width_ratio * mass)
        total += abs(M)**2
    return total


def width(n=96):
    m0, m1, m2, m3 = MASSES
    x, w = np.polynomial.legendre.leggauss(n)
    lo, hi = (m2 + m3)**2, (m0 - m1)**2
    total = 0.
    for xi, wi in zip(x, w):
        s23 = lo + (hi - lo) * (xi + 1) / 2
        sq = np.sqrt(s23)
        E2 = (s23 - m3**2 + m2**2) / (2 * sq)
        E1 = (m0**2 - s23 - m1**2) / (2 * sq)
        P2, P1 = np.sqrt(E2**2 - m2**2), np.sqrt(E1**2 - m1**2)
        a, b = (E1 + E2)**2 - (P1 + P2)**2, (E1 + E2)**2 - (P1 - P2)**2
        inner = 0.
        for xj, wj in zip(x, w):
            s12 = a + (b - a) * (xj + 1) / 2
            inner += wj * squared(invariants_to_momenta(MASSES, s12, s23), 0.) * (b - a) / 2
        total += wi * inner * (hi - lo) / 2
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
    print('// width (Gauss-Legendre, n = 64 and 96):')
    print('%.17g' % width(64))
    print('%.17g' % width(96))


if __name__ == '__main__':
    main()
