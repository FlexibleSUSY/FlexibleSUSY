"""Generic tree-level diagrams of a scalar decaying into a scalar and two
fermions, S0(p0) -> S1(p1) F2(p2) F3(p3).

All diagrams have the single fermion chain [ubar2 ... v3] (a chain written
the other way round is brought into this form with the reversal identity of
ffff.py; with Denner's rules there is no relative sign between diagrams).
Diagram kinds:

  (1, 'S'): scalar X between (S0, S1) and (F2, F3), q^2 = s23:
            M = -gA [ubar2 B v3] / (q^2 - M^2)
  (1, 'V'): vector X, the S0-S1-X vertex is gA (p0 + p1)^mu (incoming S0,
            outgoing S1):
            M = -gA (p0 + p1)_mu (-g^{mu nu} + kappa q^mu q^nu)
                [ubar2 gamma_nu B v3] / (q^2 - M^2)
  (2, 'F'): fermion propagator, S0 at the vertex with F2, q^2 = s13:
            M = -[ubar2 A (k-slash + M) B v3] / (q^2 - M^2),  k = p2 - p0
  (3, 'F'): fermion propagator, S0 at the vertex with F3, q^2 = s12:
            M = -[ubar2 A (k-slash + M) B v3] / (q^2 - M^2),  k = p1 + p2

k is the momentum along the fermion flow (from v3 to ubar2), A = aL PL + aR PR
at the vertex with F2, B = bL PL + bR PR (gamma_nu B for a vector X) at the
vertex with F3, gA = aL.  i A, i B, i gA (p0 + p1) are the Feynman rules, the
propagators i/(q^2 - M^2), -i(g - kappa q q)/(q^2 - M^2), i(k-slash + M)/(q^2 - M^2).

D has the couplings aL, aR, bL, bR, kappa kD and propagator mass mD; E has
cL, cR, dL, dR, kE, mE.
"""

import ffff

KINDS = [(1, 'S'), (1, 'V'), (2, 'F'), (3, 'F')]


def diagram_terms(kind, cpl, kappa, mass, index):
    """terms of M_D: list of (factors, [chain])"""
    aL, aR, bL, bR = cpl
    bar, unbar = (2, 'u'), (3, 'v')
    if kind == (1, 'S'):
        return [(['(-1)', aL], [(bar, [('chi', bL, bR)], unbar, [])])]
    if kind == (1, 'V'):
        return [
            # -gA (p0 + p1)_mu (-g^{mu nu}) [gamma_nu B]
            (['(-1)', '(-1)', aL], [(bar, [('slash', 'p0+p1'), ('chi', bL, bR)], unbar, [])]),
            # -gA kappa ((p0 + p1).q) [q-slash B], q = p2 + p3
            (['(-1)', kappa, aL, '(p0.p2+p0.p3+p1.p2+p1.p3)'],
             [(bar, [('slash', 'p2+p3'), ('chi', bL, bR)], unbar, [])]),
        ]
    if kind == (2, 'F'):
        k = [(+1, 'p2'), (-1, 'p0')]
    elif kind == (3, 'F'):
        k = [(+1, 'p1'), (+1, 'p2')]
    else:
        raise ValueError(kind)
    return [(['(-1)'], [(bar, [('chi', aL, aR), ('prop', k, mass), ('chi', bL, bR)], unbar, [])])]


def interference(kindD, kindE):
    """FORM expression of sum_spins M_D M_E^* (without denominators)"""
    tD = diagram_terms(kindD, ('aL', 'aR', 'bL', 'bR'), 'kD', 'mD', 'mu')
    tE = diagram_terms(kindE, ('cL', 'cR', 'dL', 'dR'), 'kE', 'mE', 'nu')
    exprs = []
    for fD, chD in tD:
        for fE, chE in tE:
            chains = chD + [ffff.conj_chain(c) for c in chE]
            fac = fD + [ffff.conj_factor(f) for f in fE]
            chains = [(c[0], c[1], c[2], []) for c in chains]
            loops = ffff.close_loops(chains)
            for c in [c for l in loops for c in l]:
                fac += c[3]
            traces = [ffff.form_loop(l, n + 1) for n, l in enumerate(loops)]
            exprs.append('*'.join(fac + traces))
    return exprs


def form_program(kindD, kindE):
    exprs = interference(kindD, kindE)
    lines = ['#-', 'Off statistics;', 'V p0,p1,p2,p3;', 'I mu,nu;',
             'S m0,m1,m2,m3,s12,s13,s23,kD,kE,mD,mE;',
             'S aL,aR,bL,bR,cL,cR,dL,dR;',
             'S aLc,aRc,bLc,bRc,cLc,cRc,dLc,dRc;',
             'L F = ' + '\n  + '.join(exprs) + ';',
             'trace4,1;', 'contract;',
             'id p0 = p1+p2+p3;']
    rules = {
        'p1.p1': 'm1^2', 'p2.p2': 'm2^2', 'p3.p3': 'm3^2',
        'p1.p2': '(s12-m1^2-m2^2)/2', 'p1.p3': '(s13-m1^2-m3^2)/2',
        'p2.p3': '(s23-m2^2-m3^2)/2',
    }
    for k, v in rules.items():
        lines.append('id %s = %s;' % (k, v))
    lines += ['if (count(e_,1) > 0) exit "Levi-Civita tensor left";',
              'B aL,aR,bL,bR,aLc,aRc,bLc,bRc,cL,cR,dL,dR,cLc,cRc,dLc,dRc,kD,kE,mD,mE;',
              'Format nospaces;', 'Format 255;', 'Print +s;', '.end']
    return '\n'.join(lines) + '\n'


def kind_name(kind):
    return 'K%d%s' % kind


def pairs():
    return [(KINDS[a], KINDS[b]) for a in range(len(KINDS)) for b in range(a, len(KINDS))]
