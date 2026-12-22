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

"""Generate the anomalous dimensions of the lepton-flavour-violating
sectors of the weak effective theory (WET) below the electroweak scale
for FlexibleSUSY from the Python package wilson
(https://github.com/wilson-eft/wilson, MIT licence; Aebischer, Kumar,
Straub, arXiv:1804.05033).

The sectors mue, mutau and taue of wilson's WET running contain the
lepton dipoles, the four-lepton operators and the semileptonic operators
with one lepton-flavour-changing current (74 operators each, JMS basis
of Jenkins, Manohar, Stoffer, arXiv:1709.04486).  wilson runs them with
the one-loop QCD and QED anomalous dimensions, QCD resummed and QED to
first order in alpha_e (wilson/run/wet/rge.py).

Usage:
    utils/generate_lfv_wet_running.py [--reference]

writes src/observables/lfv_running/wet_adm.cpp; with --reference also the
reference values of test/test_lfv_wet_running.cpp to
test/data/lfv_wet_running/reference.txt.  Run it from the root of the
FlexibleSUSY directory when wilson changes its anomalous dimensions.
"""

import argparse
import os
import random
import shutil
import subprocess
import sys

import numpy as np
import sympy

import wilson
from wilson import wcxf
from wilson.run.wet import adm, definitions, rge

SECTORS = ['mue', 'mutau', 'taue']
FLAVOURS = {'mue': [3, 4, 5], 'mutau': [4, 5], 'taue': [4, 5]}
MASSES = ['m_u', 'm_d', 'm_s', 'm_c', 'm_b', 'm_e', 'm_mu', 'm_tau']
OUT = os.path.join('src', 'observables', 'lfv_running', 'wet_adm.cpp')
REF = os.path.join('test', 'data', 'lfv_wet_running', 'reference.txt')


def cxx_double(x):
    """exact C++ literal of a rational or a float"""
    x = sympy.nsimplify(x, rational=True) if isinstance(x, (int, float)) else x
    if isinstance(x, sympy.Rational):
        if x.q == 1:
            return f'{x.p}.'
        return f'{x.p}./{x.q}.'
    return repr(float(x))


def cxx_expr(e):
    """C++ expression of a sympy expression in the masses"""
    e = sympy.nsimplify(sympy.simplify(e), rational=True)
    if e.is_Number:
        return cxx_double(e)
    code = sympy.ccode(e)
    for m in MASSES:
        code = code.replace(m, 'p.' + m)
    return code


def keys(sector):
    return definitions.coeffs[sector]


def flavio_keys(sector):
    return list(wcxf.Basis['WET', 'flavio'].sectors[sector].keys())


def translation(sector):
    """matrix T with C_JMS = T C_flavio (real, independent of the parameters)"""
    jk, fk = keys(sector), flavio_keys(sector)
    T = np.zeros((len(jk), len(fk)))
    for j, k in enumerate(fk):
        out = wcxf.WC('WET', 'flavio', 100., {k: 1.0}).translate('JMS').dict
        for kk, v in out.items():
            if kk in jk:
                T[jk.index(kk), j] = float(v)
    return T


def sparse(M, tol=1e-14):
    return [(i, j, M[i, j]) for i, j in zip(*np.nonzero(np.abs(M) > tol))]


def qed_matrix(sector):
    A = getattr(adm, 'adm_e_' + sector)(5, *[1.0] * 8)
    for f in FLAVOURS[sector]:
        B = getattr(adm, 'adm_e_' + sector)(f, *[1.3] * 8)
        assert np.array_equal(A, B), 'QED ADM depends on f or the masses'
    return A


def qcd_entries(sector, f):
    syms = sympy.symbols(MASSES, positive=True)
    A = getattr(adm, 'adm_s_' + sector)(f, *syms)
    A = np.asarray(A, dtype=object)
    return [(i, j, A[i, j]) for i in range(A.shape[0]) for j in range(A.shape[1])
            if A[i, j] != 0]


def permissible(sector, f):
    perm = rge.get_permissible_wcs(sector, f)
    return list(range(len(keys(sector)))) if perm == 'all' else list(perm)


def dipoles(sector):
    """indices of the dipoles and the mass that normalizes them (rge.scale_C)"""
    return [(i, rge.get_m(k)) for i, k in enumerate(keys(sector))
            if k.split('_')[0] in rge.lgamma + rge.qgamma + rge.qG]


def format_names(name, names):
    body = ',\n'.join(f'   "{n}"' for n in names)
    return f'const std::array<std::string_view, n_operators> {name} = {{\n{body}\n}};\n'


def format_entries(name, entries):
    body = ',\n'.join(f'   {{{i}, {j}, {cxx_double(v) if not isinstance(v, float) else repr(v)}}}'
                      for i, j, v in entries)
    return f'const std::array<Entry, {len(entries)}> {name} = {{{{\n{body}\n}}}};\n'


def format_indices(name, idx):
    body = ', '.join(str(i) for i in idx)
    return f'const std::array<int, {len(idx)}> {name} = {{{body}}};\n'


def generate():
    out = []
    out.append(f'''// ====================================================================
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

// Generated by utils/generate_lfv_wet_running.py from wilson {wilson.__version__}
// (https://github.com/wilson-eft/wilson, MIT licence, Copyright (c) 2018
// Jason Aebischer, Jacky Kumar, David M. Straub).  Do not edit.

#include "observables/lfv_running/wet_adm.hpp"

#include <array>
#include <span>
#include <string_view>

namespace flexiblesusy::lfv_running::detail {{

namespace {{

''')
    for s in SECTORS:
        jk = keys(s)
        assert len(jk) == 74 and len(flavio_keys(s)) == 74
        T = translation(s)
        Tinv = np.linalg.inv(T)
        assert np.allclose(T @ Tinv, np.eye(74), atol=1e-12)
        out.append(format_names(f'jms_names_{s}', jk))
        out.append(format_names(f'flavio_names_{s}', flavio_keys(s)))
        out.append(format_entries(f'flavio_to_jms_{s}', [(i, j, float(v)) for i, j, v in sparse(T)]))
        out.append(format_entries(f'jms_to_flavio_{s}', [(i, j, float(sympy.nsimplify(v, rational=True, tolerance=1e-12))) for i, j, v in sparse(Tinv)]))
        out.append(format_entries(f'qed_{s}', [(i, j, sympy.nsimplify(v, rational=True)) for i, j, v in sparse(qed_matrix(s))]))
        for f in FLAVOURS[s]:
            if f != 5:
                out.append(format_indices(f'permissible_{s}_{f}', permissible(s, f)))
        d = dipoles(s)
        out.append(format_indices(f'dipoles_{s}', [i for i, _ in d]))
        out.append(format_names_masses(f'dipole_masses_{s}', [m for _, m in d]))

    out.append('} // anonymous namespace\n\n')

    # QCD matrices
    for s in SECTORS:
        out.append(f'void fill_qcd_{s}(int f, const Parameters& p, Matrix& A)\n{{\n   A.setZero();\n   switch (f) {{\n')
        for f in FLAVOURS[s]:
            out.append(f'   case {f}:\n')
            for i, j, e in qcd_entries(s, f):
                out.append(f'      A({i}, {j}) = {cxx_expr(e)};\n')
            out.append('      break;\n')
        out.append('   default:\n      throw_invalid_flavours(f);\n   }\n}\n\n')

    # sector table
    out.append('const Sector_data& get_sector_data(Sector sector)\n{\n')
    for s in SECTORS:
        out.append(f'''   static const Sector_data data_{s} {{
      jms_names_{s}, flavio_names_{s},
      flavio_to_jms_{s}, jms_to_flavio_{s}, qed_{s},
      {"std::span<const int>(permissible_" + s + "_3)" if 3 in FLAVOURS[s] else "std::span<const int>()"},
      {"std::span<const int>(permissible_" + s + "_4)"},
      {min(FLAVOURS[s])},
      dipoles_{s}, dipole_masses_{s}, fill_qcd_{s}
   }};
''')
    out.append('   switch (sector) {\n')
    for s in SECTORS:
        out.append(f'   case Sector::{s}: return data_{s};\n')
    out.append('   }\n   throw_invalid_sector();\n}\n\n')
    out.append('} // namespace flexiblesusy::lfv_running::detail\n')
    return ''.join(out)


def format_names_masses(name, masses):
    enum = {'m_e': 'Mass::e', 'm_mu': 'Mass::mu', 'm_tau': 'Mass::tau',
            'm_u': 'Mass::u', 'm_c': 'Mass::c', 'm_d': 'Mass::d', 'm_s': 'Mass::s', 'm_b': 'Mass::b'}
    body = ', '.join(enum[m] for m in masses)
    return f'const std::array<Mass, {len(masses)}> {name} = {{{body}}};\n'


# --------------------------------------------------------------------
# reference values for the test

def wilson_parameters(scale, f):
    """running parameters as wilson uses them (WETrunner._get_running_parameters,
    which takes the number of flavours from the EFT of the runner)"""
    from wilson.run.wet.classes import WETrunner
    eft = {5: 'WET', 4: 'WET-4', 3: 'WET-3'}[f]
    r = WETrunner(wcxf.WC(eft, 'JMS', 100., {'egamma_12': 1e-10}))
    assert r.f == f
    return r._get_running_parameters(scale, f)


def reference():
    rnd = random.Random(1)
    lines = ['# sector f scale_in scale_out ; params_in ; params_out ; C_in (Re Im)... ; C_out (Re Im)...']
    pnames = ['alpha_s', 'alpha_e'] + MASSES
    # single segments with given parameters (rge.run_sector)
    for s in SECTORS:
        jk = keys(s)
        for f, (si, so) in [(5, (900., 4.18)), (5, (250., 30.)), (4, (4.18, 1.8)), (3, (1.28, 1.0))]:
            if f not in FLAVOURS[s]:
                continue
            perm = permissible(s, f)
            C = {jk[i]: complex(rnd.uniform(-1, 1), rnd.uniform(-1, 1)) * 1e-9 for i in perm}
            pi, po = wilson_parameters(si, f), wilson_parameters(so, f)
            eta = pi['alpha_s'] / po['alpha_s']
            Cout = rge.run_sector(s, C, eta, f, pi, po)
            cin = ' '.join(f'{C.get(k, 0).real!r} {C.get(k, 0).imag!r}' for k in jk)
            cout = ' '.join(f'{complex(Cout.get(k, 0)).real!r} {complex(Cout.get(k, 0)).imag!r}' for k in jk)
            lines.append(f'segment {s} {f} {si!r} {so!r} ; '
                         + ' '.join(repr(float(pi[n])) for n in pnames) + ' ; '
                         + ' '.join(repr(float(po[n])) for n in pnames) + ' ; '
                         + cin + ' ; ' + cout)
    # full runs across the thresholds (wilson.Wilson.match_run)
    for s in SECTORS:
        jk = keys(s)
        for f_out, so in [(4, 1.0), (3, 1.0), (4, 1.8)]:
            if f_out not in FLAVOURS[s] or (s != 'mue' and so == 1.0):
                continue
            si = 900.
            C = {k: complex(rnd.uniform(-1, 1), rnd.uniform(-1, 1)) * 1e-9 for k in jk}
            w = wilson.Wilson({k: v for k, v in C.items()}, scale=si, eft='WET', basis='JMS')
            out = w.match_run(so, eft=f'WET-{f_out}', basis='JMS', sectors=(s,)).dict
            points = [(si, 5), (4.2, 5), (4.2, 4)]
            points += [(1.3, 4), (1.3, 3), (so, 3)] if f_out == 3 else [(so, 4)]
            pts = ' '.join(f'{sc!r} {f} ' + ' '.join(repr(float(wilson_parameters(sc, f)[n])) for n in pnames)
                           for sc, f in points)
            cin = ' '.join(f'{C[k].real!r} {C[k].imag!r}' for k in jk)
            cout = ' '.join(f'{complex(out.get(k, 0)).real!r} {complex(out.get(k, 0)).imag!r}' for k in jk)
            lines.append(f'full {s} {f_out} {si!r} {so!r} ; {len(points)} ; {pts} ; {cin} ; {cout}')
    return '\n'.join(lines) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--reference', action='store_true', help='also write the test reference values')
    args = ap.parse_args()
    if not os.path.isdir('src') or not os.path.isdir('meta'):
        sys.exit('run from the root of the FlexibleSUSY directory')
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
