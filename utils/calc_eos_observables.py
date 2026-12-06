#!/usr/bin/env python3
"""Calculates b -> s l l and b -> c l nu observables with EOS from the Wilson
coefficients that FlexibleSUSY writes to WC_<model>.json (WCxf format,
flavio basis).

Usage:

   calc_eos_observables.py WC_<model>.json

The coefficients are run in the weak effective theory to the scale of EOS
(4.2 GeV) and translated to the EOS basis with the wilson package; EOS uses
the sum of the Standard Model values and these new-physics contributions
(option model=WET). Each observable is printed with its Standard Model
prediction and the ratio of the two.

Only the sectors that wilson translates to the EOS basis are passed to EOS:
b -> s gamma, b -> s l l (l = e, mu), b -> s four-quark operators, and
b -> c l nu, b -> u l nu. Meson mixing and b -> s nu nu are not translated
by wilson; use calc_flavio_observables.py for them.

Requires the eoshep (EOS) and wilson packages.
"""

import argparse
import sys

# EOS observable, kinematics, options (in addition to model=WET)
Q2_BIN = {'q2_mu_min': 1.1, 'q2_mu_max': 6.0, 'q2_e_min': 1.1, 'q2_e_max': 6.0}
BTOK = {'tag': 'BFS2004', 'form-factors': 'BSZ2015'}
OBSERVABLES = [
    ('B->X_sgamma::BR(E_min)@NLO', {'E_min': 1.6}, {}),
    ('B_q->ll::BR', {}, {'q': 's', 'l': 'mu'}),
    ('B->Kll::R_K', Q2_BIN, BTOK),
    ('B->K^*ll::R_K^*', Q2_BIN, BTOK),
    ('B->Kll::BR', {'q2_min': 1.1, 'q2_max': 6.0}, {**BTOK, 'l': 'mu'}),
    ('B->K^*ll::BR', {'q2_min': 1.1, 'q2_max': 6.0}, {**BTOK, 'l': 'mu'}),
    # q^2 from m_l^2 to (m_B - m_D(*))^2
    ('B->Dlnu::R_D', {'q2_mu_min': 0.0112, 'q2_mu_max': 11.62,
                      'q2_tau_min': 3.157, 'q2_tau_max': 11.62},
     {'form-factors': 'BSZ2015'}),
    ('B->D^*lnu::R_D^*', {'q2_mu_min': 0.0112, 'q2_mu_max': 10.68,
                          'q2_tau_min': 3.157, 'q2_tau_max': 10.68},
     {'form-factors': 'BSZ2015'}),
]

# renormalization scale of the b -> s and b -> c coefficients in EOS
SCALE = 4.2


def eos_coefficients(coeffs, names):
    """Returns the new-physics contributions to the EOS parameters,
    translated from the WCxf coefficients with wilson"""
    import numpy as np
    from wilson.translate.wet import JMS_to_EOS

    jms = coeffs.match_run(SCALE, 'WET', 'JMS')
    # JMS_to_EOS directly, because wilson 2.5.2 returns b->s::c5 as an array
    # of length 1, which match_run(..., 'EOS') can't convert
    result = {}
    for key, value in JMS_to_EOS(jms.dict, SCALE).items():
        value = complex(np.squeeze(value))
        if key in names:
            result[key] = value.real
        else:
            # charged currents: wilson gives 'cbmunumu::cVL', EOS has
            # 'cbmunumu::Re{cVL}' and 'cbmunumu::Im{cVL}'
            sector, coeff = key.split('::')
            for part, x in (('Re', value.real), ('Im', value.imag)):
                name = f'{sector}::{part}{{{coeff}}}'
                if name in names:
                    result[name] = x
    return result


def main():
    """Main program"""
    parser = argparse.ArgumentParser(
        description=__doc__.split('\n\n', maxsplit=1)[0])
    parser.add_argument('json_file', help='WCxf file written by FlexibleSUSY')
    args = parser.parse_args()

    import eos
    from wilson import Wilson

    try:
        with open(args.json_file, 'r', encoding='utf-8') as json_file:
            coeffs = Wilson.load_wc(json_file)
    except OSError as error:
        sys.exit(f'error: cannot read {args.json_file}: {error}')

    sm_parameters = eos.Parameters.Defaults()
    np_parameters = eos.Parameters.Defaults()
    names = {str(p.name()) for p in np_parameters}
    for name, value in eos_coefficients(coeffs, names).items():
        np_parameters.set(name, np_parameters[name].evaluate() + value)

    for name, kinematics, options in OBSERVABLES:
        options = eos.Options({**options, 'model': 'WET'})
        values = [eos.Observable.make(name, parameters,
                                      eos.Kinematics(kinematics),
                                      options).evaluate()
                  for parameters in (np_parameters, sm_parameters)]
        np_value, sm_value = values
        ratio = f'{np_value/sm_value:.6f}' if sm_value != 0 else '-'
        print(f'{name:28s} = {np_value:.6e}   SM: {sm_value:.6e}'
              f'   ratio: {ratio}')


if __name__ == '__main__':
    main()
