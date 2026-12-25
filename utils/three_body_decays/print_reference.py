"""Prints reference values of the spin-summed |M|^2 of F0 -> F1 F2 F3 for
test/test_three_body_decays.cpp, calculated with explicit Dirac spinors
(check_numeric.py), for one diagram of each of the six kinds.

usage: python3 print_reference.py
"""

import itertools

import numpy as np

import ffff
from check_numeric import amplitude, dot, random_point

MASSES = [500., 120., 30., 7.]

# (pairing, 'S' or 'V', aL, aR, bL, bR, boson mass, kappa)
DIAGRAMS = [
    (1, 'S', 0.3 + 0.1j, -0.2 + 0.4j, 0.7 - 0.3j, 0.1 + 0.2j, 610., 0.),
    (1, 'V', 0.5 - 0.2j, 0.1 + 0.3j, -0.4 + 0.1j, 0.6 + 0.0j, 91.2, 1 / 91.2**2),
    (2, 'S', -0.1 + 0.5j, 0.3 - 0.3j, 0.2 + 0.2j, -0.5 + 0.1j, 720., 0.),
    (2, 'V', 0.2 + 0.2j, -0.6 + 0.1j, 0.3 - 0.4j, 0.1 - 0.1j, 850., 1 / 850.**2),
    (3, 'S', 0.4 - 0.1j, 0.2 + 0.6j, -0.3 - 0.2j, 0.4 + 0.3j, 680., 0.),
    (3, 'V', -0.3 + 0.3j, 0.5 + 0.2j, 0.1 + 0.5j, -0.2 - 0.4j, 900., 1 / 900.**2),
]


def squared(ps, width_ratio):
    total = 0.
    s = {1: dot(ps[2] + ps[3], ps[2] + ps[3]),
         2: dot(ps[1] + ps[3], ps[1] + ps[3]),
         3: dot(ps[1] + ps[2], ps[1] + ps[2])}
    for spins in itertools.product((0, 1), repeat=4):
        M = 0
        for p, x, aL, aR, bL, bR, mass, kappa in DIAGRAMS:
            cpl = {'aL': aL, 'aR': aR, 'bL': bL, 'bR': bR}
            den = s[p] - mass**2 + 1j * mass * (width_ratio * mass)
            M += amplitude((p, x), ps, MASSES, spins, cpl, ('aL', 'aR', 'bL', 'bR'), kappa) / den
        total += abs(M)**2
    return total


def main():
    # without widths, and with Gamma = 0.05 M for every propagator
    for width_ratio in (0., 0.05):
        print('// Gamma/M = %g' % width_ratio)
        rng = np.random.default_rng(3)
        for _ in range(3):
            ps = random_point(rng, MASSES)
            s12 = dot(ps[1] + ps[2], ps[1] + ps[2])
            s23 = dot(ps[2] + ps[3], ps[2] + ps[3])
            print('{%.17g, %.17g, %.17g},' % (s12, s23, squared(ps, width_ratio)))


if __name__ == '__main__':
    main()
