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
prediction and the ratio of the two (the difference for observables that
vanish or cross zero: A_FB, S(B -> K* gamma), S(Bs -> mu mu)). With
--flavio, the ratio (difference) that flavio predicts for the corresponding
observable is printed as well, if flavio has it, with flavio's A_FB
multiplied by -1 to EOS's sign convention, as a
cross-check of the two codes (the absolute values differ by the hadronic
inputs, e.g. Bs -> mu mu is the prompt branching ratio in EOS and the
time-integrated one in flavio).

The non-local contributions to B -> K(*) l l are those of EOS's
GvDV2020 model, which agrees with flavio on the effect of C7: with the QCD
factorization of BFS2004, Delta C7 = -0.06 changes BR(B0 -> K* mu mu) in
[1.1, 6] GeV^2 by +2.2%, compared with -0.16% (GvDV2020) and +0.04% (flavio).

Only the sectors that wilson translates to the EOS basis are passed to EOS:
b -> s gamma, b -> s l l (l = e, mu), b -> s four-quark operators, B_s
mixing, and b -> c l nu, b -> u l nu. The observables are B -> Xs gamma,
B -> K* gamma; Bs -> mu mu; R_K, R_K*, B -> K(*) mu mu (with P'_5, F_L,
A_FB), Bs -> phi mu mu, Lambda_b -> Lambda mu mu, B -> Xs l l; Delta M_s;
B -> tau nu, B_c -> tau nu, R_D, R_D*, F_L(D*) for tau, R_pi, R_Ds, R_Ds*,
R_Lambda_c, R_J/psi. b -> s nu nu, b -> d and the other meson mixings are
not translated by wilson; use calc_flavio_observables.py for them.

Requires the eoshep (EOS) and wilson packages, and flavio for --flavio.
"""

import argparse
import sys
from typing import NamedTuple

# An observable is given by an EOS observable (name, kinematics, options in
# addition to model=WET) and the corresponding flavio observable (name,
# arguments), or by the quotient ('/', numerator, denominator) of two of them.
# For observables that can vanish in the Standard Model, the difference
# NP - SM is printed instead of the ratio NP/SM (diff=True); flavio_sign=-1
# marks observables that flavio defines with the opposite sign.
class Obs(NamedTuple):
    """Observable calculated with EOS and its counterpart in flavio"""
    label: str
    eos: tuple
    flavio: tuple | None = None
    diff: bool = False
    flavio_sign: int = 1


def q2_bin(q2_min, q2_max):
    """Kinematics of an integrated q^2 bin"""
    return {'q2_min': q2_min, 'q2_max': q2_max}


def q2_ratio(q2_max):
    """Kinematics of a ratio R(tau/mu) over the full q^2 range"""
    return {'q2_mu_min': M_MU**2, 'q2_mu_max': q2_max,
            'q2_tau_min': M_TAU**2, 'q2_tau_max': q2_max}


M_MU = 0.10566
M_TAU = 1.77693
# (m_B - m_X)^2: the end points of the q^2 ranges of the charged currents
Q2_MAX_D = 11.62
Q2_MAX_DSTAR = 10.68
Q2_MAX_PI = (5.27966 - 0.13957)**2
Q2_MAX_DS = (5.36692 - 1.96835)**2
Q2_MAX_DSSTAR = (5.36692 - 2.1122)**2
Q2_MAX_LAMBDAC = (5.6196 - 2.28646)**2
Q2_MAX_JPSI = (6.2745 - 3.0969)**2

Q2_BIN = {'q2_mu_min': 1.1, 'q2_mu_max': 6.0, 'q2_e_min': 1.1, 'q2_e_max': 6.0}
LOW_Q2 = q2_bin(1.1, 6.0)
# B+ -> K l l and B0 -> K* l l, as in flavio
BTOK = {'tag': 'GvDV2020', 'form-factors': 'BSZ2015', 'q': 'u'}
BTOKSTAR = {'tag': 'GvDV2020', 'form-factors': 'BSZ2015', 'q': 'd'}
BSTOPHI = {'tag': 'GvDV2020', 'form-factors': 'BSZ2015'}
MU = {'l': 'mu'}
TAU = {'l': 'tau'}
BSZ = {'form-factors': 'BSZ2015'}
# QCD factorization is the only model of EOS for B -> K* gamma
KSTARGAMMA = {'tag': 'BFS2004', 'form-factors': 'BSZ2015', 'q': 'd'}

OBSERVABLES = [
    # b -> s gamma
    Obs('B->X_sgamma::BR(E_min)@NLO',
        ('B->X_sgamma::BR(E_min)@NLO', {'E_min': 1.6}, {}),
        ('BR(B->Xsgamma)', ())),
    Obs('B->K^*gamma::BR', ('B->K^*gamma::BR', {}, KSTARGAMMA),
        ('BR(B0->K*gamma)', ())),
    Obs('B->K^*gamma::S_K^*gamma', ('B->K^*gamma::S_K^*gamma', {}, KSTARGAMMA),
        ('S_K*gamma', ()), diff=True),
    # B_s -> mu mu
    Obs('B_q->ll::BR', ('B_q->ll::BR', {}, {'q': 's', **MU}),
        ('BR(Bs->mumu)', ())),
    Obs('B_q->ll::A_DeltaGamma', ('B_q->ll::A_DeltaGamma', {}, {'q': 's', **MU}),
        ('ADeltaGamma(Bs->mumu)', ())),
    Obs('B_q->ll::S', ('B_q->ll::S', {}, {'q': 's', **MU}), diff=True),
    # b -> s l l
    Obs('B->Kll::R_K', ('B->Kll::R_K', Q2_BIN, BTOK),
        ('<Rmue>(B+->Kll)', (1.1, 6.0))),
    Obs('B->K^*ll::R_K^*', ('B->K^*ll::R_K^*', Q2_BIN, BTOKSTAR),
        ('<Rmue>(B0->K*ll)', (1.1, 6.0))),
    Obs('B->Kll::BR', ('B->Kll::BR', LOW_Q2, {**BTOK, **MU}),
        ('<dBR/dq2>(B+->Kmumu)', (1.1, 6.0))),
    Obs('B->K^*ll::BR', ('B->K^*ll::BR', LOW_Q2, {**BTOKSTAR, **MU}),
        ('<dBR/dq2>(B0->K*mumu)', (1.1, 6.0))),
    # angular observables of B0 -> K* mu mu
    Obs("B->K^*ll::P'_5", ("B->K^*ll::P'_5", LOW_Q2, {**BTOKSTAR, **MU}),
        ('<P5p>(B0->K*mumu)', (1.1, 6.0))),
    Obs('B->K^*ll::F_L', ('B->K^*ll::F_L', LOW_Q2, {**BTOKSTAR, **MU}),
        ('<FL>(B0->K*mumu)', (1.1, 6.0))),
    Obs('B->K^*ll::A_FB', ('B->K^*ll::A_FB', LOW_Q2, {**BTOKSTAR, **MU}),
        ('<AFB>(B0->K*mumu)', (1.1, 6.0)), diff=True, flavio_sign=-1),
    Obs('B_s->phill::BR', ('B_s->phill::BR', LOW_Q2, {**BSTOPHI, **MU}),
        ('<dBR/dq2>(Bs->phimumu)', (1.1, 6.0))),
    Obs('B_s->phill::F_L', ('B_s->phill::F_L', LOW_Q2, {**BSTOPHI, **MU}),
        ('<FL>(Bs->phimumu)', (1.1, 6.0))),
    Obs('Lambda_b->Lambdall::BR@LowRecoil',
        ('Lambda_b->Lambdall::BR@LowRecoil', q2_bin(15.0, 20.0), MU),
        ('<dBR/dq2>(Lambdab->Lambdamumu)', (15.0, 20.0))),
    Obs('B->X_sll::BR@HLMW2005', ('B->X_sll::BR@HLMW2005', q2_bin(1.0, 6.0), MU),
        ('<BR>(B->Xsmumu)', (1.0, 6.0))),
    # B_s mixing
    Obs('B_s<->Bbar_s::DeltaM', ('B_s<->Bbar_s::DeltaM', {}, {}),
        ('DeltaM_s', ())),
    # b -> c l nu, b -> u l nu
    Obs('B_u->lnu::BR', ('B_u->lnu::BR', {}, {'q': 'u', **TAU}),
        ('BR(B+->taunu)', ())),
    Obs('B_c->lnu::BR', ('B_c->lnu::BR', {}, {'q': 'c', **TAU}),
        ('BR(Bc->taunu)', ())),
    Obs('B->Dlnu::R_D', ('B->Dlnu::R_D', q2_ratio(Q2_MAX_D), BSZ),
        ('Rtaul(B->Dlnu)', ())),
    Obs('B->D^*lnu::R_D^*', ('B->D^*lnu::R_D^*', q2_ratio(Q2_MAX_DSTAR), BSZ),
        ('Rtaul(B->D*lnu)', ())),
    Obs('B->D^*lnu::F_L (tau)',
        ('B->D^*lnu::F_L', q2_bin(M_TAU**2, Q2_MAX_DSTAR), {**BSZ, **TAU}),
        ('/', ('BR_L(B0->D*taunu)', ()), ('BR(B0->D*taunu)', ()))),
    Obs('B->pilnu::R_pi', ('B->pilnu::R_pi', q2_ratio(Q2_MAX_PI), {}),
        ('/', ('BR(B0->pitaunu)', ()), ('BR(B0->pimunu)', ()))),
    Obs('B_s->D_slnu::R_D_s', ('B_s->D_slnu::R_D_s', q2_ratio(Q2_MAX_DS), {})),
    Obs('B_s->D_s^*lnu::R_D_s^*',
        ('B_s->D_s^*lnu::R_D_s^*', q2_ratio(Q2_MAX_DSSTAR), {})),
    Obs('Lambda_b->Lambda_clnu::R(Lambda_c)',
        ('Lambda_b->Lambda_clnu::R(Lambda_c)', q2_ratio(Q2_MAX_LAMBDAC), {})),
    Obs('B_c->J/psilnu::R_J/psi',
        ('/', ('B_c->J/psilnu::BR', q2_bin(M_TAU**2, Q2_MAX_JPSI), TAU),
         ('B_c->J/psilnu::BR', q2_bin(M_MU**2, Q2_MAX_JPSI), MU))),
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

    # wilson 2.5.2 (_JMS_to_EOS_I) translates the Delta B = 2 coefficients
    # with +sqrt(2)/(4 G_F (V_tb V_ts^*)^2), although its EOS basis defines the
    # operators with a factor -4 G_F/sqrt(2) (V_tb V_ts^*)^2: the sign is wrong
    # (EOS's Standard Model sbsb::Re{c1} > 0, flavio's CVLL_bsbs < 0)
    for name in result:
        if name.startswith('sbsb::'):
            result[name] = -result[name]

    # the real-only b->s::c8 and c8' are affected by the bug of the real and
    # imaginary parts above, with the imaginary part lost: take them from the flavio basis, which has the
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

    def eos_value(spec, parameters):
        if spec[0] == '/':
            return (eos_value(spec[1], parameters)
                    / eos_value(spec[2], parameters))
        name, kinematics, options = spec
        return eos.Observable.make(
            name, parameters, eos.Kinematics(kinematics),
            eos.Options({**options, 'model': 'WET'})).evaluate()

    def flavio_value(spec, wc):
        """flavio's prediction, Standard Model for wc = None"""
        if spec[0] == '/':
            return flavio_value(spec[1], wc) / flavio_value(spec[2], wc)
        name, obs_args = spec
        if wc is None:
            return flavio.sm_prediction(name, *obs_args)
        return flavio.np_prediction(name, wc, *obs_args)

    def compare(np_value, sm_value, diff):
        if diff:
            return f'{np_value - sm_value:+.4e}'
        return f'{np_value/sm_value:.6f}' if sm_value != 0 else '-'

    for obs in OBSERVABLES:
        np_value = eos_value(obs.eos, np_parameters)
        sm_value = eos_value(obs.eos, sm_parameters)
        line = (f'{obs.label:36s} = {np_value: .6e}   SM: {sm_value: .6e}   '
                + ('diff:  ' if obs.diff else 'ratio: ')
                + compare(np_value, sm_value, obs.diff))
        if args.flavio and obs.flavio is not None:
            flavio_np = obs.flavio_sign*flavio_value(obs.flavio, coeffs)
            flavio_sm = obs.flavio_sign*flavio_value(obs.flavio, None)
            line += '   flavio: ' + compare(flavio_np, flavio_sm, obs.diff)
        print(line)

if __name__ == '__main__':
    main()
