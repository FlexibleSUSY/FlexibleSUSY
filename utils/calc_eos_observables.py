#!/usr/bin/env python3
"""Calculates b -> s l l and b -> c l nu observables with EOS from the Wilson
coefficients that FlexibleSUSY writes to WC_<model>.json (WCxf format,
flavio basis).

Usage:

   calc_eos_observables.py [--flavio] WC_<model>.json

The coefficients are run in the weak effective theory to the scale of EOS
(4.2 GeV) and translated to the EOS basis with the wilson package; EOS uses
the sum of the Standard Model values and these new-physics contributions
(option model=WET). Each observable is printed with its Standard Model
prediction and the ratio of the two. With --flavio, the ratio that flavio
predicts for the corresponding observable is printed as well, as a
cross-check of the two codes (the absolute values differ by the hadronic
inputs, e.g. Bs -> mu mu is the prompt branching ratio in EOS and the
time-integrated one in flavio).

The non-local contributions to B -> K(*) l l are those of EOS's
GvDV2020 model, which agrees with flavio on the effect of C7: with the QCD
factorization of BFS2004, Delta C7 = -0.06 changes BR(B0 -> K* mu mu) in
[1.1, 6] GeV^2 by +2.2%, compared with -0.16% (GvDV2020) and +0.04% (flavio).

Only the sectors that wilson translates to the EOS basis are passed to EOS:
b -> s gamma, b -> s l l (l = e, mu), b -> s four-quark operators, and
b -> c l nu, b -> u l nu. Meson mixing and b -> s nu nu are not translated
by wilson; use calc_flavio_observables.py for them.

Requires the eoshep (EOS) and wilson packages, and flavio for --flavio.
"""

import argparse
import sys

# EOS observable, kinematics, options (in addition to model=WET), and the
# corresponding flavio observable with its arguments
Q2_BIN = {'q2_mu_min': 1.1, 'q2_mu_max': 6.0, 'q2_e_min': 1.1, 'q2_e_max': 6.0}
# B+ -> K l l and B0 -> K* l l, as in flavio
BTOK = {'tag': 'GvDV2020', 'form-factors': 'BSZ2015', 'q': 'u'}
BTOKSTAR = {'tag': 'GvDV2020', 'form-factors': 'BSZ2015', 'q': 'd'}
OBSERVABLES = [
    ('B->X_sgamma::BR(E_min)@NLO', {'E_min': 1.6}, {},
     'BR(B->Xsgamma)', ()),
    ('B_q->ll::BR', {}, {'q': 's', 'l': 'mu'}, 'BR(Bs->mumu)', ()),
    ('B->Kll::R_K', Q2_BIN, BTOK, '<Rmue>(B+->Kll)', (1.1, 6.0)),
    ('B->K^*ll::R_K^*', Q2_BIN, BTOKSTAR, '<Rmue>(B0->K*ll)', (1.1, 6.0)),
    ('B->Kll::BR', {'q2_min': 1.1, 'q2_max': 6.0}, {**BTOK, 'l': 'mu'},
     '<dBR/dq2>(B+->Kmumu)', (1.1, 6.0)),
    ('B->K^*ll::BR', {'q2_min': 1.1, 'q2_max': 6.0}, {**BTOKSTAR, 'l': 'mu'},
     '<dBR/dq2>(B0->K*mumu)', (1.1, 6.0)),
    # q^2 from m_l^2 to (m_B - m_D(*))^2
    ('B->Dlnu::R_D', {'q2_mu_min': 0.0112, 'q2_mu_max': 11.62,
                      'q2_tau_min': 3.157, 'q2_tau_max': 11.62},
     {'form-factors': 'BSZ2015'}, 'Rtaul(B->Dlnu)', ()),
    ('B->D^*lnu::R_D^*', {'q2_mu_min': 0.0112, 'q2_mu_max': 10.68,
                          'q2_tau_min': 3.157, 'q2_tau_max': 10.68},
     {'form-factors': 'BSZ2015'}, 'Rtaul(B->D*lnu)', ()),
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
    eos_dict = {key: complex(np.squeeze(value))
                for key, value in JMS_to_EOS(jms.dict, SCALE).items()}

    result = {}
    for key, value in eos_dict.items():
        if '::Im{' in key:
            continue
        if '::Re{' in key:
            # wilson 2.5.2 (Fierz_to_EOS_lep, Fierz_to_EOS_chrom) takes the
            # real and imaginary parts before it multiplies them by the
            # complex factor sqrt(2)/(4 G_F V_tb V_ts^*), so both are
            # complex; their sum Re + i Im is still the coefficient
            value += 1j*eos_dict.get(key.replace('::Re{', '::Im{'), 0)
            for part, x in (('Re', value.real), ('Im', value.imag)):
                name = key.replace('::Re{', f'::{part}{{')
                if name in names:
                    result[name] = x
        elif key in names:
            result[key] = value.real
        else:
            # charged currents: wilson gives 'cbmunumu::cVL', EOS has
            # 'cbmunumu::Re{cVL}' and 'cbmunumu::Im{cVL}'
            sector, coeff = key.split('::')
            for part, x in (('Re', value.real), ('Im', value.imag)):
                name = f'{sector}::{part}{{{coeff}}}'
                if name in names:
                    result[name] = x

    # the real-only b->s::c8 and c8' are affected by the same bug, with the
    # imaginary part lost: take them from the flavio basis, which has the
    # same normalization
    flavio_dict = coeffs.match_run(SCALE, 'WET', 'flavio').dict
    for eos_name, flavio_name in (('b->s::c8', 'C8_bs'),
                                  ("b->s::c8'", 'C8p_bs')):
        if eos_name in names and eos_name in result:
            result[eos_name] = complex(flavio_dict.get(flavio_name, 0)).real

    return result


def main():
    """Main program"""
    parser = argparse.ArgumentParser(
        description=__doc__.split('\n\n', maxsplit=1)[0])
    parser.add_argument('json_file', help='WCxf file written by FlexibleSUSY')
    parser.add_argument('--flavio', action='store_true',
                        help='print the ratio predicted by flavio as well')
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

    if args.flavio:
        import flavio

    for name, kinematics, options, flavio_name, flavio_args in OBSERVABLES:
        options = eos.Options({**options, 'model': 'WET'})
        values = [eos.Observable.make(name, parameters,
                                      eos.Kinematics(kinematics),
                                      options).evaluate()
                  for parameters in (np_parameters, sm_parameters)]
        np_value, sm_value = values
        ratio = f'{np_value/sm_value:.6f}' if sm_value != 0 else '-'
        line = (f'{name:28s} = {np_value:.6e}   SM: {sm_value:.6e}'
                f'   ratio: {ratio}')
        if args.flavio:
            flavio_ratio = (
                flavio.np_prediction(flavio_name, coeffs, *flavio_args)
                / flavio.sm_prediction(flavio_name, *flavio_args))
            line += f'   flavio: {flavio_ratio:.6f}'
        print(line)


if __name__ == '__main__':
    main()
