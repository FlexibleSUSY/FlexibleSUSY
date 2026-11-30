#!/usr/bin/env python3
"""Calculates flavour observables with flavio from the Wilson coefficients
that FlexibleSUSY writes to WC_<model>.json (WCxf format, flavio basis).

Usage:

   calc_flavio_observables.py WC_<model>.json [observable ...]

An observable that depends on arguments, e.g. a q^2 bin, is given as
name:arg1:arg2, e.g. '<Rmue>(B+->Kll):1.1:6'. Without observables, one or
more observables for each sector that FlexibleSUSY writes are calculated
(see DEFAULT_OBSERVABLES): b -> s gamma, b -> d gamma, b -> s l l',
b -> d l l', s -> d l l' (including lepton flavour violating final states),
b -> s nu nu, b -> d nu nu, s -> d nu nu and the charged currents
d -> u l nu (P -> l nu, R(D), R(D*)) and meson mixing (Delta M_s,
Delta M_d, S_psiphi, S_psiK, eps_K, x_D) and lepton flavour violation (l -> l' gamma, mu -> e conversion,
tau -> rho l, pi l, K l). Each observable is printed
with its Standard Model prediction and the ratio of the two (if the
Standard Model prediction isn't zero).
Requires the flavio and wilson packages.

Coefficients that are missing in the file are taken as zero by flavio:
R_K and R_K* need the coefficients of b -> s mu mu and b -> s e e, and the
decays into nu nu (summed over the neutrino flavours) those of all three
neutrinos.
"""

import argparse
import sys

DEFAULT_OBSERVABLES = [
    # b -> s gamma, b -> d gamma
    'BR(B->Xsgamma)',
    'BR(B->Xdgamma)',
    # b -> s l l
    'BR(Bs->mumu)',
    'BR(Bs->tautau)',
    '<Rmue>(B+->Kll):1.1:6',
    '<Rmue>(B0->K*ll):1.1:6',
    '<BR>(B->Xsmumu):1:6',
    # b -> s l l' (lepton flavour violating)
    'BR(Bs->emu,mue)',
    'BR(B+->Kemu,mue)',
    'BR(B+->Kmutau,taumu)',
    # b -> d l l
    'BR(B0->mumu)',
    'BR(B0->tautau)',
    # b -> d l l' (lepton flavour violating)
    'BR(B0->emu,mue)',
    # s -> d l l
    'BR(KL->mumu)',
    'BR(KS->mumu)',
    # s -> d l l' (lepton flavour violating)
    'BR(KL->emu,mue)',
    # b -> s nu nu
    'BR(B+->Knunu)',
    'BR(B0->K*nunu)',
    # b -> d nu nu
    'BR(B+->pinunu)',
    # s -> d nu nu
    'BR(K+->pinunu)',
    'BR(KL->pinunu)',
    # charged currents d -> u l nu
    'BR(pi+->enu)',
    'BR(K+->munu)',
    'Remu(K+->lnu)',
    'BR(D+->munu)',
    'BR(Ds->munu)',
    'BR(Ds->taunu)',
    'BR(B+->taunu)',
    'Rtaul(B->Dlnu)',
    'Rtaul(B->D*lnu)',
    # meson mixing (Delta F = 2)
    'DeltaM_s',
    'DeltaM_d',
    'S_psiphi',
    'S_psiK',
    'eps_K',
    'x_D',
    # lepton flavour violation: dipoles, mu -> e conversion, tau decays
    'BR(mu->egamma)',
    'BR(tau->mugamma)',
    'CR(mu->e, Au)',
    'BR(tau->rhomu)',
    'BR(tau->pimu)',
    'BR(tau->pie)',
    'BR(tau->Kmu)',
    'BR(tau->Ke)',
]


def parse_observable(text):
    """Splits 'name:arg1:arg2' into the name and the list of arguments"""
    name, *args = text.split(':')
    return name, [float(a) for a in args]


def main():
    """Main program"""
    parser = argparse.ArgumentParser(
        description=__doc__.split('\n\n', maxsplit=1)[0])
    parser.add_argument('json_file', help='WCxf file written by FlexibleSUSY')
    parser.add_argument('observables', nargs='*', default=DEFAULT_OBSERVABLES,
                        help='flavio observables (default: %(default)s)')
    args = parser.parse_args()

    import flavio
    from wilson import Wilson

    try:
        with open(args.json_file, 'r', encoding='utf-8') as json_file:
            coeffs = Wilson.load_wc(json_file)
    except OSError as error:
        sys.exit(f'error: cannot read {args.json_file}: {error}')

    for obs in args.observables:
        name, obs_args = parse_observable(obs)
        np_value = flavio.np_prediction(name, coeffs, *obs_args)
        sm_value = flavio.sm_prediction(name, *obs_args)
        ratio = f'{np_value/sm_value:.6f}' if sm_value != 0 else '-'
        print(f'{obs:24s} = {np_value:.6e}   SM: {sm_value:.6e}'
              f'   ratio: {ratio}')


if __name__ == '__main__':
    main()
