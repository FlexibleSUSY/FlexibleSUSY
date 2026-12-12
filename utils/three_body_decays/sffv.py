"""Generic tree-level diagrams of a scalar decaying into two fermions and a
massive vector boson, S0(p0) -> F1(p1) F2(p2) V3(p3).

All diagrams have the single fermion chain [ubar1 ... v2].  Diagram kinds
(pairing = final-state particle at the vertex with S0, q^2 of the propagator
as in ffff.py):

  (1, 'F'): fermion propagator, S0 at the vertex with F1, V3 at the vertex
            with F2, q^2 = s23:
            M = -[ubar1 A (k-slash + M) gamma^mu B v2] eps*_mu / den,  k = p1 - p0
  (2, 'F'): fermion propagator, S0 at the vertex with F2, V3 at the vertex
            with F1, q^2 = s13:
            M = -[ubar1 gamma^mu A (k-slash + M) B v2] eps*_mu / den,  k = p1 + p3
  (3, 'S'): scalar propagator X, S0 -> X V3 (coupling gA (p0 + q)^mu, with
            incoming S0 and outgoing X, q = p1 + p2), X -> F1 F2, q^2 = s12:
            M = -gA (p0 + q).eps* [ubar1 B v2] / den
  (3, 'V'): vector propagator X, S0 -> X V3 (coupling gA g^{mu nu}), q^2 = s12:
            M = -gA eps*_mu (-g^{mu rho} + kappa q^mu q^rho) [ubar1 gamma_rho B v2] / den

A = aL PL + aR PR, B = bL PL + bR PR (with gamma^mu at the vertex of V3 or
of the vector propagator); gA = aL.  The vertex at F1 has the couplings a,
the one at F2 the couplings b (for (3, X) b belongs to the X-F1-F2 vertex).
k is the momentum along the fermion flow (from v2 to ubar1).

The polarization sum of V3 is -g_{mu nu} + kV p3_mu p3_nu, kV = 1/M3^2, so
sum_pol M_D M_E^* = -J_D.J_E^* + kV (p3.J_D)(p3.J_E^*) with M = eps*.J.

D has the couplings aL, aR, bL, bR, kappa kD, propagator mass mD; E has cL,
cR, dL, dR, kE, mE.
"""

import ffff

KINDS = [(1, 'F'), (2, 'F'), (3, 'S'), (3, 'V')]


def diagram_terms(kind, cpl, kappa, mass, index, pol):
    """terms of J_D contracted with the polarization slot pol:
    ('index', name) for eps_mu -> index name, ('vector', 'p3') for p3"""
    aL, aR, bL, bR = cpl
    bar, unbar = (1, 'u'), (2, 'v')
    if pol[0] == 'index':
        gam = ('gam', pol[1])
        def vec(v):  # v_mu eps^mu
            return '%s(%s)' % (v, pol[1])
    else:
        gam = ('slash', pol[1])
        def vec(v):
            return '%s.%s' % (v, pol[1])
    if kind == (1, 'F'):
        k = [(+1, 'p1'), (-1, 'p0')]
        return [(['(-1)'], [(bar, [('chi', aL, aR), ('prop', k, mass), gam, ('chi', bL, bR)], unbar, [])])]
    if kind == (2, 'F'):
        k = [(+1, 'p1'), (+1, 'p3')]
        return [(['(-1)'], [(bar, [gam, ('chi', aL, aR), ('prop', k, mass), ('chi', bL, bR)], unbar, [])])]
    if kind == (3, 'S'):
        # (p0 + q).eps with q = p1 + p2 = p0 - p3: 2 p0 - p3
        return [(['(-1)', aL, '(2*%s-%s)' % (vec('p0'), vec('p3'))],
                 [(bar, [('chi', bL, bR)], unbar, [])])]
    if kind == (3, 'V'):
        return [
            # -gA eps*_mu (-g^{mu rho}) gamma_rho B
            (['(-1)', '(-1)', aL], [(bar, [gam, ('chi', bL, bR)], unbar, [])]),
            # -gA kappa (q.eps*) q-slash B
            (['(-1)', kappa, aL, '(%s+%s)' % (vec('p1'), vec('p2'))],
             [(bar, [('slash', 'p1+p2'), ('chi', bL, bR)], unbar, [])]),
        ]
    raise ValueError(kind)


def interference(kindD, kindE):
    """FORM expression of sum_{spins, pol} M_D M_E^* (without denominators)"""
    exprs = []
    for pol, pre in ((('index', 'rho'), ['(-1)']), (('vector', 'p3'), ['kV'])):
        tD = diagram_terms(kindD, ('aL', 'aR', 'bL', 'bR'), 'kD', 'mD', 'mu', pol)
        tE = diagram_terms(kindE, ('cL', 'cR', 'dL', 'dR'), 'kE', 'mE', 'nu', pol)
        for fD, chD in tD:
            for fE, chE in tE:
                chains = chD + [ffff.conj_chain(c) for c in chE]
                fac = pre + fD + [ffff.conj_factor(f) for f in fE]
                chains = [(c[0], c[1], c[2], []) for c in chains]
                loops = ffff.close_loops(chains)
                for c in [c for l in loops for c in l]:
                    fac += c[3]
                traces = [ffff.form_loop(l, n + 1) for n, l in enumerate(loops)]
                exprs.append('*'.join(fac + traces))
    return exprs


def form_program(kindD, kindE):
    exprs = interference(kindD, kindE)
    lines = ['#-', 'Off statistics;', 'V p0,p1,p2,p3;', 'I mu,nu,rho;',
             'S m0,m1,m2,m3,s12,s13,s23,kD,kE,mD,mE,kV;',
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
    # the polarization sum of the external vector: kV = 1/m3^2
    lines.append('id kV = 1/m3^2;')
    lines += ['if (count(e_,1) > 0) exit "Levi-Civita tensor left";',
              'B aL,aR,bL,bR,aLc,aRc,bLc,bRc,cL,cR,dL,dR,cLc,cRc,dLc,dRc,kD,kE,mD,mE;',
              'Format nospaces;', 'Format 255;', 'Print +s;', '.end']
    return '\n'.join(lines) + '\n'


def kind_name(kind):
    return 'K%d%s' % kind


def pairs():
    return [(KINDS[a], KINDS[b]) for a in range(len(KINDS)) for b in range(a, len(KINDS))]
