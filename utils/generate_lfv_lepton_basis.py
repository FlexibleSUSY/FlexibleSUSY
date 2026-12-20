#!/usr/bin/env python3
# ====================================================================
# This file is part of FlexibleSUSY.
#
# FlexibleSUSY is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License,
# or (at your option) any later version.
#
# FlexibleSUSY is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with FlexibleSUSY.  If not, see
# <http://www.gnu.org/licenses/>.
# ====================================================================

"""Generate the change of basis between the four-lepton coefficients of
FlexibleSUSY's BrLTo3L observable and the JMS basis of the weak
effective theory (Jenkins, Manohar, Stoffer, arXiv:1709.04486; WCxf
conventions, L = sum_k C_k O_k + h.c.), in which the coefficients are run
(src/observables/lfv_running/running.hpp).

BrLTo3L describes the transition l_i -> l_o by the coefficients
C_XY (X, Y = L, R; order SLL, SLR, SRL, SRR, VLL, VLR, VRL, VRR, TLL, TRR)
of the amplitude structures [o Gamma_X i][a Gamma_Y a] for a spectator
pair of generation a: the t-channel penguins and the boxes (all
diagrams).  When a == o or a == i the penguins also contribute in the
crossed channel, which the antisymmetrization below adds.

The operators are represented by their flavour/spinor tensors
G[x1, x2, x3, x4] of psibar_x1 psi_x2 psibar_x3 psi_x4 (x = flavour and
Dirac index); two operators are equal iff their tensors antisymmetrized
with the Fermi signs agree, and the amplitude of an external state is a
slot of this tensor.  For each spectator the JMS coefficients follow by
solving a linear system, whose solution is checked to be unique.  The
script checks that the crossing reproduces BrLTo3L's Fierz
transformation for identical final leptons (fierz() in
templates/observables/br_l_to_3l.cpp.in) and that the decay channels
agree with the mapping to the flavio basis of FlexibleSUSY's WCxf output.

It also generates the change of basis of the semileptonic coefficients of
LToLConversion, C_XY of [o Gamma_X i][q Gamma_Y q] for q = u, c, d, s, b
(X: lepton, Y: quark), and checks that the vector and scalar couplings of
mu -> e conversion agree with those of flavio (after wilson's translation
from the JMS to the flavio basis).

Usage:
    utils/generate_lfv_lepton_basis.py [--reference]

writes src/observables/lfv_running/lepton_basis_data.cpp; with
--reference also the reference values of test/test_lfv_lepton_basis.cpp
to test/data/lfv_wet_running/lepton_basis.txt.  Needs numpy, sympy and
wilson (only for the JMS operator names and their order).
"""

import argparse
import os
import shutil
import subprocess
import sys

import numpy as np
import sympy

import wilson
from wilson import wcxf
from wilson.run.wet import definitions

OUT = os.path.join('src', 'observables', 'lfv_running', 'lepton_basis_data.cpp')
REF = os.path.join('test', 'data', 'lfv_wet_running', 'lepton_basis.txt')

# sector: (i, o), generations of the decaying and the outgoing lepton
SECTORS = {'mue': (1, 0), 'mutau': (2, 1), 'taue': (2, 0)}
NF = 3

# ------------------------------------------------------------------------
# Dirac algebra (chiral basis, metric (+,-,-,-), sigma = i/2 [g, g])

_I2 = np.eye(2)
_Z2 = np.zeros((2, 2))
_PAULI = [np.array([[0, 1], [1, 0]], complex),
          np.array([[0, -1j], [1j, 0]], complex),
          np.array([[1, 0], [0, -1]], complex)]
G0 = np.block([[_Z2, _I2], [_I2, _Z2]]).astype(complex)
GAMMA = [G0] + [np.block([[_Z2, s], [-s, _Z2]]) for s in _PAULI]
G5 = np.block([[-_I2, _Z2], [_Z2, _I2]]).astype(complex)
PROJ = {'L': (np.eye(4) - G5) / 2, 'R': (np.eye(4) + G5) / 2}
ETA = np.diag([1., -1., -1., -1.])
SIGMA = [[0.5j * (GAMMA[m] @ GAMMA[n] - GAMMA[n] @ GAMMA[m]) for n in range(4)]
         for m in range(4)]

# BrLTo3L's coefficients
FS_OPS = [('S', 'L', 'L'), ('S', 'L', 'R'), ('S', 'R', 'L'), ('S', 'R', 'R'),
          ('V', 'L', 'L'), ('V', 'L', 'R'), ('V', 'R', 'L'), ('V', 'R', 'R'),
          ('T', 'L', 'L'), ('T', 'R', 'R')]


def structure(kind, x, y):
    """Gamma_x (x) Gamma_y with contracted Lorentz indices: list of
    (sign, Gamma, Gamma')"""
    px, py = PROJ[x], PROJ[y]
    if kind == 'S':
        return [(1., px, py)]
    if kind == 'V':
        return [(ETA[m, m], GAMMA[m] @ px, GAMMA[m] @ py) for m in range(4)]
    if kind == 'T':
        return [(ETA[m, m] * ETA[n, n], SIGMA[m][n] @ px, SIGMA[m][n] @ py)
                for m in range(4) for n in range(4)]
    raise ValueError(kind)


def spinor_tensor(kind, x, y):
    return sum(s * np.einsum('ab,cd->abcd', a, b) for s, a, b in structure(kind, x, y))


def bar(g):
    return G0 @ g.conj().T @ G0


def op(kind, x, y, flavours, c=1.):
    """(psibar_f1 Gamma psi_f2)(psibar_f3 Gamma' psi_f4) as list of terms"""
    return [(c * s, flavours, a, b) for s, a, b in structure(kind, x, y)]


def hc(terms):
    return [(np.conj(c), (f2, f1, f4, f3), bar(a), bar(b))
            for c, (f1, f2, f3, f4), a, b in terms]


def tensor(terms):
    t = np.zeros((NF, 4) * 4, complex)
    for c, (f1, f2, f3, f4), a, b in terms:
        t[f1, :, f2, :, f3, :, f4, :] += c * np.einsum('ab,cd->abcd', a, b)
    return t


def antisymmetrize(t):
    """psibar_x1 psi_x2 psibar_x3 psi_x4 changes sign under x1 <-> x3 and
    under x2 <-> x4"""
    return (t - t.transpose(4, 5, 2, 3, 0, 1, 6, 7)
            - t.transpose(0, 1, 6, 7, 4, 5, 2, 3)
            + t.transpose(4, 5, 6, 7, 0, 1, 2, 3))


def slot(t, f):
    return t[f[0], :, f[1], :, f[2], :, f[3], :]


def fs_terms(coeffs, o, i, a):
    terms = []
    for c, (kind, x, y) in zip(coeffs, FS_OPS):
        if c != 0:
            terms += op(kind, x, y, (o, i, a, a), c)
    return terms


def decompose(amp):
    """amplitude slot (4,4,4,4) as coefficients of the 10 structures"""
    b = np.array([spinor_tensor(*k).ravel() for k in FS_OPS]).T
    x = np.linalg.lstsq(b, amp.ravel(), rcond=None)[0]
    assert np.allclose(b @ x, amp.ravel(), atol=1e-12), 'not in the span'
    return x


# ------------------------------------------------------------------------
# JMS operators

def jms_names(sector):
    return definitions.coeffs[sector]


def jms_terms(key):
    name, idx = key.split('_')
    f = tuple(int(x) - 1 for x in idx)
    kinds = {'VeeLL': ('V', 'L', 'L'), 'VeeRR': ('V', 'R', 'R'),
             'VeeLR': ('V', 'L', 'R'), 'SeeRR': ('S', 'R', 'R')}
    return op(*kinds[name], f)


def flavour_change(f):
    out = [0] * NF
    out[f[0]] += 1
    out[f[2]] += 1
    out[f[1]] -= 1
    out[f[3]] -= 1
    return tuple(out)


def four_lepton_operators(sector):
    """(key, conj, antisymmetrized tensor of the part of C O + h.c. that
    changes i -> o, per unit C (conj false) or per unit conj(C))"""
    i, o = SECTORS[sector]
    want = [0] * NF
    want[o] += 1
    want[i] -= 1
    want = tuple(want)
    out = []
    for k in jms_names(sector):
        if not k.startswith(('Vee', 'See')):
            continue
        terms = jms_terms(k)
        f = tuple(int(x) - 1 for x in k.split('_')[1])
        if flavour_change(f) == want:
            out.append((k, False, antisymmetrize(tensor(terms))))
        else:
            assert flavour_change(f) == tuple(-x for x in want), k
            out.append((k, True, antisymmetrize(tensor(hc(terms)))))
    return out


def spectator_operators(sector, a):
    i, o = SECTORS[sector]
    f = (o, i, a, a)
    ops = [(k, cj, t) for k, cj, t in four_lepton_operators(sector)
           if np.abs(slot(t, f)).max() > 1e-12]
    return f, ops


def to_jms(sector, a):
    """z = Mt t + Mb b, with z_k = C_k (conj false) or conj(C_k)"""
    i, o = SECTORS[sector]
    f, ops = spectator_operators(sector, a)
    m = np.array([slot(t, f).ravel() for _, _, t in ops]).T
    assert np.linalg.matrix_rank(m) == len(ops), 'redundant operators'
    pinv = np.linalg.pinv(m)
    mt = np.zeros((len(ops), 10), complex)
    mb = np.zeros((len(ops), 10), complex)
    for n in range(10):
        unit = np.zeros(10)
        unit[n] = 1
        amp = slot(antisymmetrize(tensor(fs_terms(unit, o, i, a))), f)
        mt[:, n] = pinv @ amp.ravel()
        assert np.allclose(m @ mt[:, n], amp.ravel(), atol=1e-12)
        mb[:, n] = pinv @ spinor_tensor(*FS_OPS[n]).ravel()
    return ops, rationalize(mt), rationalize(mb)


def from_jms(sector, a):
    """amplitude coefficients = R z"""
    f, ops = spectator_operators(sector, a)
    r = np.array([decompose(slot(t, f)) for _, _, t in ops]).T
    return ops, rationalize(r)


def rationalize(m):
    assert np.abs(m.imag).max() < 1e-12
    out = np.empty(m.shape, dtype=object)
    for idx, v in np.ndenumerate(m.real):
        q = sympy.nsimplify(v, rational=True, tolerance=1e-12)
        assert abs(float(q) - v) < 1e-12 and q.q <= 64, v
        out[idx] = q
    return out


# ------------------------------------------------------------------------
# checks

def fs_fierz(t):
    """fierz() of br_l_to_3l.cpp.in without boxes"""
    return np.array([t[0] / 2 - 6 * t[8], t[1] - 2 * t[5], t[2] - 2 * t[6],
                     t[3] / 2 - 6 * t[9], 2 * t[4], t[5] - t[1] / 2,
                     t[6] - t[2] / 2, 2 * t[7], 1.5 * t[8] - t[0] / 8,
                     1.5 * t[9] - t[3] / 8])


def fs_same(tu):
    """CXYl of BrLTo3L for identical final leptons from the amplitude"""
    return np.array([2 * tu[0], 0, 0, 2 * tu[3], tu[4] / 2, tu[5], tu[6],
                     tu[7] / 2, 0, 0])


def flavio_mapping(c, i, o, a):
    """mapping of FlexibleSUSY's WCxf output (flavio basis) for the decay
    channels, translated to JMS names"""
    sll, slr, srl, srr, vll, vlr, vrl, vrr, tll, trr = c
    n = ['e', 'mu', 'tau']
    li, lo, la = n[i], n[o], n[a]
    io, oi, aa = li + lo, lo + li, la + la
    cj = np.conj
    if o == a:
        d = [('CVLL_' + aa + io, vll), ('CVLR_' + io + aa, vlr),
             ('CVLR_' + aa + io, vrl), ('CVRR_' + aa + io, vrr),
             ('CSRR_' + aa + io, srr), ('CSRR_' + aa + oi, cj(sll))]
    elif o > a:
        d = [('CVLL_' + aa + io, vll), ('CVLR_' + io + aa, vlr),
             ('CVLR_' + aa + io, vrl), ('CVRR_' + aa + io, vrr),
             ('CSRR_' + aa + io, srr - 4 * trr), ('CSRR_' + li + la + la + lo, -8 * trr),
             ('CSRR_' + aa + oi, cj(sll - 4 * tll)), ('CSRR_' + lo + la + la + li, -8 * cj(tll)),
             ('CVLR_' + li + la + la + lo, -0.5 * slr), ('CVLR_' + lo + la + la + li, -0.5 * cj(srl))]
    else:
        d = [('CVLL_' + la + lo + li + la, vll), ('CVLR_' + io + aa, vlr),
             ('CVLR_' + aa + io, vrl), ('CVRR_' + la + lo + li + la, vrr),
             ('CSRR_' + io + aa, srr - 4 * trr), ('CSRR_' + la + lo + li + la, -8 * trr),
             ('CSRR_' + aa + oi, cj(sll - 4 * tll)), ('CSRR_' + lo + la + la + li, -8 * cj(tll)),
             ('CVLR_' + li + la + la + lo, -0.5 * slr), ('CVLR_' + la + lo + li + la, -0.5 * srl)]
    import json
    import pkgutil
    f2j = {v: k for k, v in json.loads(pkgutil.get_data('wilson', 'data/flavio_jms_lfv.json')).items()}
    out = {}
    for k, v in d:
        out[f2j[k]] = out.get(f2j[k], 0) + v
    return out


def check():
    rng = np.random.default_rng(1)

    def rnd():
        return rng.normal(size=10) + 1j * rng.normal(size=10)

    # crossing for identical final leptons = fierz() of BrLTo3L
    for n in range(10):
        t = np.zeros(10)
        t[n] = 1
        amp = slot(antisymmetrize(tensor(fs_terms(t, 0, 1, 0))), (0, 1, 0, 0))
        assert np.allclose(decompose(amp), fs_fierz(t)), FS_OPS[n]

    for s, (i, o) in SECTORS.items():
        for a in range(NF):
            ops, mt, mb = to_jms(s, a)
            _, r = from_jms(s, a)
            mt, mb, r = (np.array(x, dtype=float) for x in (mt, mb, r))
            # round trip: amplitude of the t-channel coefficients
            t = rnd()
            amp = slot(antisymmetrize(tensor(fs_terms(t, o, i, a))), (o, i, a, a))
            assert np.allclose(r @ (mt @ t), decompose(amp))
            # boxes: a valid (antisymmetric) amplitude is reproduced
            b = decompose(slot(antisymmetrize(tensor(fs_terms(rnd(), o, i, a))), (o, i, a, a)))
            assert np.allclose(r @ (mb @ b), b)
            if a >= i:
                continue
            # decay channels: FlexibleSUSY's mapping to the flavio basis
            if a == o:
                c = fs_same(b)
                z = mb @ b
            else:
                c = rnd()
                z = mb @ c
            mine = {k: (np.conj(v) if cj else v) for (k, cj, _), v in zip(ops, z)}
            ref = flavio_mapping(c, i, o, a)
            for k in set(mine) | set(ref):
                assert abs(mine.get(k, 0) - ref.get(k, 0)) < 1e-10, (s, a, k)


# ------------------------------------------------------------------------
# semileptonic operators (LToLConversion)
#
# LToLConversion describes the transition l_i -> l_o by the coefficients
# C_XY of [o Gamma_X i][q Gamma_Y q] for each quark q, in the order of
# FS_OPS (X: lepton, Y: quark).  Leptons and quarks are different fields,
# so the amplitude of an operator is its spinor tensor (no crossing).

# quarks of the semileptonic operators: (name, type, generation)
QUARKS = [('u', 'u', 0), ('c', 'u', 1), ('d', 'd', 0), ('s', 'd', 1), ('b', 'd', 2)]

# JMS semileptonic operators: (kind, lepton chirality, quark chirality),
# and whether the quark bilinear comes first in the name
SEMI_KINDS = {
    'SeuRL': ('S', 'R', 'L', False), 'SeuRR': ('S', 'R', 'R', False),
    'TeuRR': ('T', 'R', 'R', False), 'VeuLL': ('V', 'L', 'L', False),
    'VeuLR': ('V', 'L', 'R', False), 'VueLR': ('V', 'R', 'L', True),
    'VeuRR': ('V', 'R', 'R', False),
    'SedRL': ('S', 'R', 'L', False), 'SedRR': ('S', 'R', 'R', False),
    'TedRR': ('T', 'R', 'R', False), 'VedLL': ('V', 'L', 'L', False),
    'VedLR': ('V', 'L', 'R', False), 'VdeLR': ('V', 'R', 'L', True),
    'VedRR': ('V', 'R', 'R', False),
}


def semi_tensor(kind, x, y, conj):
    """spinor tensor (lbar, l, qbar, q) of (lbar Gamma_x l)(qbar Gamma_y q),
    or of its h.c. (lepton indices swapped by the caller)"""
    if conj:
        return sum(s * np.einsum('ab,cd->abcd', bar(a), bar(b))
                   for s, a, b in structure(kind, x, y))
    return spinor_tensor(kind, x, y)


def semileptonic_operators(sector, quark):
    """(key, conj, spinor tensor of the part of C O + h.c. that changes
    i -> o, per unit C or conj(C)) for the quark (name, type, generation)"""
    i, o = SECTORS[sector]
    _, typ, g = quark
    ops = []
    for k in jms_names(sector):
        name, idx = k.split('_')
        if name not in SEMI_KINDS or ('u' if 'u' in name[1:3] else 'd') != typ:
            continue
        kind, x, y, quark_first = SEMI_KINDS[name]
        f = tuple(int(c) - 1 for c in idx)
        lep, qrk = (f[2:], f[:2]) if quark_first else (f[:2], f[2:])
        if qrk != (g, g):
            continue
        if lep == (o, i):
            ops.append((k, False, semi_tensor(kind, x, y, False)))
        elif lep == (i, o):
            ops.append((k, True, semi_tensor(kind, x, y, True)))
    return ops


def semi_to_jms(sector, quark):
    """z = M c, with z_k = C_k (conj false) or conj(C_k)"""
    ops = semileptonic_operators(sector, quark)
    m = np.array([t.ravel() for _, _, t in ops]).T
    assert m.shape[1] == 10 and np.linalg.matrix_rank(m) == 10, (sector, quark)
    mt = np.zeros((10, 10), complex)
    for n in range(10):
        amp = spinor_tensor(*FS_OPS[n]).ravel()
        mt[:, n] = np.linalg.solve(m.T @ m, m.T @ amp)
        assert np.allclose(m @ mt[:, n], amp, atol=1e-12)
    return ops, rationalize(mt)


def semi_from_jms(sector, quark):
    """semileptonic amplitude coefficients = R z"""
    ops = semileptonic_operators(sector, quark)
    return ops, rationalize(np.array([decompose(t) for _, _, t in ops]).T)


def fs_conversion_couplings(c):
    """couplings of forge_conversion() for one quark from its C_XY, in the
    order of flavio_conversion_couplings: CVL, CVR, CSR, CSL (the left
    amplitude of forge_conversion() combines CVL with CSR)"""
    return np.array([(c[4] + c[5]) / 2, (c[6] + c[7]) / 2,
                     (c[2] + c[3]) / 2, (c[0] + c[1]) / 2])


def flavio_conversion_couplings(wc, q):
    """gLV, gRV, gLS, gRS of flavio's mueconversion.py (without prefactor);
    gLS enters flavio's lhc with gLV"""
    return np.array([(wc['CVLR_mue' + 2 * q] + wc['CVLL_mue' + 2 * q]) / 2,
                     (wc['CVRR_mue' + 2 * q] + wc['CVLR_' + 2 * q + 'mue']) / 2,
                     (wc['CSRR_mue' + 2 * q] + wc['CSRL_mue' + 2 * q]) / 2,
                     np.conj(wc['CSRR_emu' + 2 * q] + wc['CSRL_emu' + 2 * q]) / 2])


def check_semileptonic():
    rng = np.random.default_rng(2)
    for s in SECTORS:
        for quark in QUARKS:
            ops, mt = semi_to_jms(s, quark)
            _, r = semi_from_jms(s, quark)
            mt, r = np.array(mt, dtype=complex), np.array(r, dtype=complex)
            assert np.allclose(r @ mt, np.eye(10)), (s, quark)
    # the couplings of mu -> e conversion agree with flavio's
    for quark in QUARKS[:4]:
        q = quark[0]
        c = rng.normal(size=10) + 1j * rng.normal(size=10)
        ops, mt = semi_to_jms('mue', quark)
        z = np.array(mt, dtype=complex) @ c
        jms = {k: (np.conj(v) if cj else v) for (k, cj, _), v in zip(ops, z)}
        w = wilson.Wilson(jms, scale=10., eft='WET', basis='JMS')
        wc = w.match_run(scale=10., eft='WET', basis='flavio', sectors=('mue',))
        mine = fs_conversion_couplings(c)
        ref = flavio_conversion_couplings(wc, q)
        assert np.allclose(mine, ref, atol=1e-12), (q, mine, ref)


# ------------------------------------------------------------------------
# output

def cxx_rational(q):
    return f'{q.p}.' if q.q == 1 else f'{q.p}./{q.q}.'


def generate():
    out = [f'''// ====================================================================
// This file is part of FlexibleSUSY.
//
// FlexibleSUSY is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published
// by the Free Software Foundation, either version 3 of the License,
// or (at your option) any later version.
//
// FlexibleSUSY is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with FlexibleSUSY.  If not, see
// <http://www.gnu.org/licenses/>.
// ====================================================================

// Generated by utils/generate_lfv_lepton_basis.py (JMS operator order of
// wilson {wilson.__version__}).  Do not edit.

#include "observables/lfv_running/lepton_basis.hpp"
#include "observables/lfv_running/wet_adm.hpp"

#include <array>

namespace flexiblesusy::lfv_running::detail {{

namespace {{

''']
    data = []
    for s, (i, o) in SECTORS.items():
        names = list(jms_names(s))
        for a in range(NF):
            ops, mt, mb = to_jms(s, a)
            _, r = from_jms(s, a)
            to = []
            for row, (k, cj, _) in enumerate(ops):
                for n in range(10):
                    if mt[row, n] != 0 or mb[row, n] != 0:
                        to.append(f'   {{{names.index(k)}, {str(cj).lower()}, {n}, '
                                  f'{cxx_rational(mt[row, n])}, {cxx_rational(mb[row, n])}}}')
            fr = []
            for n in range(10):
                for col, (k, cj, _) in enumerate(ops):
                    if r[n, col] != 0:
                        fr.append(f'   {{{names.index(k)}, {str(cj).lower()}, {n}, '
                                  f'{cxx_rational(r[n, col])}, 0.}}')
            out.append(f'// {s}, spectator generation {a}: '
                       + ', '.join(k + ('*' if cj else '') for k, cj, _ in ops) + '\n')
            out.append(f'const std::array<Basis_entry, {len(to)}> to_jms_{s}_{a} = {{{{\n'
                       + ',\n'.join(to) + '\n}};\n')
            out.append(f'const std::array<Basis_entry, {len(fr)}> from_jms_{s}_{a} = {{{{\n'
                       + ',\n'.join(fr) + '\n}};\n\n')
        dip = (names.index(f'egamma_{o + 1}{i + 1}'), names.index(f'egamma_{i + 1}{o + 1}'))
        data.append((s, i, o, dip))
    out.append('} // anonymous namespace\n\n')
    out.append('const Lepton_basis_data& get_lepton_basis_data(Sector sector)\n{\n')
    for s, i, o, dip in data:
        out.append(f'''   static const Lepton_basis_data data_{s} {{
      {i}, {o}, {dip[0]}, {dip[1]},
      {{to_jms_{s}_0, to_jms_{s}_1, to_jms_{s}_2}},
      {{from_jms_{s}_0, from_jms_{s}_1, from_jms_{s}_2}}
   }};
''')
    out.append('   switch (sector) {\n')
    for s in SECTORS:
        out.append(f'   case Sector::{s}: return data_{s};\n')
    out.append('   }\n   throw_invalid_sector();\n}\n\n')
    out.append(generate_semileptonic())
    out.append('} // namespace flexiblesusy::lfv_running::detail\n')
    return ''.join(out)


def generate_semileptonic():
    """data of the semileptonic change of basis (inside namespace detail)"""
    out = ['namespace {\n\n']
    for s in SECTORS:
        names = list(jms_names(s))
        for quark in QUARKS:
            ops, mt = semi_to_jms(s, quark)
            _, r = semi_from_jms(s, quark)
            to = [f'   {{{names.index(k)}, {str(cj).lower()}, {n}, {cxx_rational(mt[row, n])}, 0.}}'
                  for row, (k, cj, _) in enumerate(ops) for n in range(10) if mt[row, n] != 0]
            fr = [f'   {{{names.index(k)}, {str(cj).lower()}, {n}, {cxx_rational(r[n, col])}, 0.}}'
                  for n in range(10) for col, (k, cj, _) in enumerate(ops) if r[n, col] != 0]
            q = quark[0]
            out.append(f'// {s}, quark {q}: '
                       + ', '.join(k + ('*' if cj else '') for k, cj, _ in ops) + '\n')
            out.append(f'const std::array<Basis_entry, {len(to)}> semi_to_jms_{s}_{q} = {{{{\n'
                       + ',\n'.join(to) + '\n}};\n')
            out.append(f'const std::array<Basis_entry, {len(fr)}> semi_from_jms_{s}_{q} = {{{{\n'
                       + ',\n'.join(fr) + '\n}};\n\n')
    out.append('} // anonymous namespace\n\n')
    out.append('const Semileptonic_basis_data& get_semileptonic_basis_data(Sector sector)\n{\n')
    qs = [q[0] for q in QUARKS]
    for s in SECTORS:
        out.append(f'''   static const Semileptonic_basis_data data_{s} {{
      {{{', '.join(f'semi_to_jms_{s}_{q}' for q in qs)}}},
      {{{', '.join(f'semi_from_jms_{s}_{q}' for q in qs)}}}
   }};
''')
    out.append('   switch (sector) {\n')
    for s in SECTORS:
        out.append(f'   case Sector::{s}: return data_{s};\n')
    out.append('   }\n   throw_invalid_sector();\n}\n\n')
    return ''.join(out)


def reference():
    """random inputs and the resulting JMS coefficients"""
    rng = np.random.default_rng(7)
    lines = ['# sector a ; t (10 complex) ; box (10 complex) ; JMS (key value) of the spectator a']
    for s, (i, o) in SECTORS.items():
        names = list(jms_names(s))
        for a in range(NF):
            ops, mt, mb = to_jms(s, a)
            mt, mb = np.array(mt, dtype=float), np.array(mb, dtype=float)
            t = rng.normal(size=10) + 1j * rng.normal(size=10)
            b = decompose(slot(antisymmetrize(tensor(fs_terms(
                rng.normal(size=10) + 1j * rng.normal(size=10), o, i, a))), (o, i, a, a)))
            z = mt @ t + mb @ b
            vals = []
            for (k, cj, _), v in zip(ops, z):
                v = np.conj(v) if cj else v
                vals.append(f'{names.index(k)} {v.real:.17g} {v.imag:.17g}')
            fmt = ' '.join(f'{x.real:.17g} {x.imag:.17g}' for x in t)
            fmb = ' '.join(f'{x.real:.17g} {x.imag:.17g}' for x in b)
            lines.append(f'{s} {a} ; {fmt} ; {fmb} ; ' + ' '.join(vals))
    return '\n'.join(lines) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--reference', action='store_true', help='also write the test reference values')
    args = ap.parse_args()
    if not os.path.isdir('src') or not os.path.isdir('meta'):
        sys.exit('run from the root of the FlexibleSUSY directory')
    check()
    check_semileptonic()
    with open(OUT, 'w') as f:
        f.write(generate())
    print('written', OUT)
    if shutil.which('clang-format'):
        subprocess.run(['clang-format', '-style=file', '-i', OUT], check=True)
    if args.reference:
        os.makedirs(os.path.dirname(REF), exist_ok=True)
        with open(REF, 'w') as f:
            f.write(reference())
        print('written', REF)


if __name__ == '__main__':
    main()
