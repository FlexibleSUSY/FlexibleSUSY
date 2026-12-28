"""Generic tree-level diagrams of a fermion decaying into three fermions.

Process: F0(p0) -> F1(p1) F2(p2) F3(p3).  Every diagram has one boson X
(scalar S or vector V) between a vertex with F0 and F_i and a vertex with the
other two fermions F_j, F_k (j < k).  Using the reversal identity

    sbar_x G s_y = - s'bar_y G' s'_x,    G' = C G^T C^-1,

(s' the spinor of the other kind, v = C ubar^T, u = C vbar^T) and Denner's
fermion-flow rules, every diagram can be written in a canonical form

    pairing 1:  [ubar1 A u0] X [ubar2 B v3],   q^2 = s23,   sign +1
    pairing 2:  [ubar2 A u0] X [ubar1 B v3],   q^2 = s13,   sign -1
    pairing 3:  [ubar3 A u0] X [ubar1 B v2],   q^2 = s12,   sign +1

The sign is the parity of the permutation of the external spinors relative to
pairing 1 (Denner).  Reversing a chain changes its sign and the parity, so the
value of a diagram doesn't change; the couplings become G'.

Vertices:  scalar  A = aL PL + aR PR,          B = bL PL + bR PR
           vector  A = gamma^mu (aL PL + aR PR), B = gamma^nu (bL PL + bR PR)
Amplitude (i M = product of i*vertex and propagator; common factors dropped):

    M_D = -sign_D [A] P(q) [B] / (q^2 - M^2),
    P = 1 (scalar),   P^{mu nu} = -g^{mu nu} + kappa q^mu q^nu (vector),

kappa = 1/M^2 in unitary gauge (0 for a massless vector).

This module builds sum_spins M_D M_E^* for two diagram kinds D, E, without the
denominators (q_D^2 - M_D^2)(q_E^2 - M_E^2)^*.  D has the couplings aL, aR,
bL, bR and kappa kD, E has cL, cR, dL, dR and kE; a trailing 'c' denotes the
complex conjugate.
"""

import itertools

PAIRINGS = {
    # pairing: (partner of 0, (j, k), sign)
    1: (1, (2, 3), +1),
    2: (2, (1, 3), -1),
    3: (3, (1, 2), +1),
}

KINDS = [(p, x) for p in (1, 2, 3) for x in ('S', 'V')]


def conj(c):
    """complex conjugate of a coupling symbol"""
    return c[:-1] if c.endswith('c') else c + 'c'


# A chain is (bar, ops, unbar, factor): bar, unbar = (particle, kind) with kind
# 'u' or 'v'; ops is a list of operators between the spinors:
#   ('gam', index), ('slash', momentum), ('chi', cL, cR) = cL PL + cR PR,
#   ('prop', [(sign, momentum), ...], mass) = k-slash + mass (fermion propagator
#   numerator, k = sum of sign*momentum along the fermion flow)
# factor is a list of FORM factors (strings) multiplying the chain.


def bar_ops(ops):
    """gamma^0 ops^dagger gamma^0"""
    res = []
    for o in reversed(ops):
        if o[0] in ('gam', 'slash', 'prop'):  # the mass is real
            res.append(o)
        elif o[0] == 'chi':
            res.append(('chi', conj(o[2]), conj(o[1])))
        else:
            raise ValueError(o)
    return res


def prime_ops(ops):
    """C ops^T C^-1; returns (sign, ops)"""
    sign = 1
    res = []
    for o in reversed(ops):
        if o[0] in ('gam', 'slash'):
            sign = -sign
            res.append(o)
        elif o[0] == 'chi':
            res.append(o)
        elif o[0] == 'prop':  # C (k-slash + m)^T C^-1 = -k-slash + m
            res.append(('prop', [(-sg, p) for sg, p in o[1]], o[2]))
        else:
            raise ValueError(o)
    return sign, res


def flip(kind):
    return 'v' if kind == 'u' else 'u'


def conj_chain(ch):
    bar, ops, unbar, fac = ch
    return (unbar, bar_ops(ops), bar, [conj_factor(f) for f in fac])


def conj_factor(f):
    """complex conjugate of a factor: only the couplings aL ... dR are complex"""
    import re
    if re.fullmatch(r'[a-d][LR]c?', f):
        return conj(f)
    return f


def reverse_chain(ch):
    bar, ops, unbar, fac = ch
    sign, ops2 = prime_ops(ops)
    sign = -sign  # the c-number identity sbar_x G s_y = - s'bar_y G' s'_x
    return ((unbar[0], flip(unbar[1])), ops2, (bar[0], flip(bar[1])),
            fac + (['(-1)'] if sign < 0 else []))


def momentum(i, pairing):
    """momentum of the propagator of a pairing"""
    _, (j, k), _ = PAIRINGS[pairing]
    return 'p%d+p%d' % (j, k)


def diagram_terms(kind, cpl, kappa, index):
    """terms of M_D: list of (factors, [chainA, chainB])"""
    pairing, x = kind
    i, (j, k), sign = PAIRINGS[pairing]
    aL, aR, bL, bR = cpl
    q = momentum(i, pairing)
    pre = ['(-1)'] if sign > 0 else []  # M = -sign [A] P [B]
    terms = []
    if x == 'S':
        A = ((i, 'u'), [('chi', aL, aR)], (0, 'u'), [])
        B = ((j, 'u'), [('chi', bL, bR)], (k, 'v'), [])
        terms.append((pre, [A, B]))
    else:
        A = ((i, 'u'), [('gam', index), ('chi', aL, aR)], (0, 'u'), [])
        B = ((j, 'u'), [('gam', index), ('chi', bL, bR)], (k, 'v'), [])
        terms.append((pre + ['(-1)'], [A, B]))
        A = ((i, 'u'), [('slash', q), ('chi', aL, aR)], (0, 'u'), [])
        B = ((j, 'u'), [('slash', q), ('chi', bL, bR)], (k, 'v'), [])
        terms.append((pre + [kappa], [A, B]))
    return terms


def close_loops(chains):
    """orders the chains into closed loops; returns the loops, each
    loop a list of chains oriented so that the unbarred end of a chain
    meets the barred end of the next one with the same particle and kind"""
    chains = list(chains)
    loops = []
    used = [False] * len(chains)
    while not all(used):
        start = used.index(False)
        used[start] = True
        loop = [chains[start]]
        first = chains[start][0]
        while True:
            end = loop[-1][2]
            if end[0] == first[0]:
                assert end[1] == first[1], (end, first)
                break
            nxt = None
            for n, ch in enumerate(chains):
                if used[n]:
                    continue
                if ch[0][0] == end[0]:
                    nxt = ch
                elif ch[2][0] == end[0]:
                    nxt = reverse_chain(ch)
                if nxt is not None:
                    used[n] = True
                    break
            assert nxt is not None
            assert nxt[0][1] == end[1], (nxt, end)
            loop.append(nxt)
        loops.append(loop)
    return loops


def form_op(o, line):
    if o[0] == 'gam':
        return 'g_(%d,%s)' % (line, o[1])
    if o[0] == 'slash':
        return '(%s)' % '+'.join('g_(%d,%s)' % (line, p) for p in o[1].split('+'))
    if o[0] == 'chi':
        return '(%s*g7_(%d)/2+%s*g6_(%d)/2)' % (o[1], line, o[2], line)
    if o[0] == 'prop':
        k = ''.join('%sg_(%d,%s)' % ('+' if sg > 0 else '-', line, p) for sg, p in o[1])
        return '(%s+%s*gi_(%d))' % (k, o[2], line)
    raise ValueError(o)


def spin_sum(particle, kind, line):
    s = '+' if kind == 'u' else '-'
    return '(g_(%d,p%d)%sm%d*gi_(%d))' % (line, particle, s, particle, line)


def form_loop(loop, line):
    factors = []
    for ch in loop:
        factors += [form_op(o, line) for o in ch[1]]
        factors.append(spin_sum(ch[2][0], ch[2][1], line))
    return '*'.join(factors)


def interference(kindD, kindE):
    """FORM expression of sum_spins M_D M_E^* (without denominators)"""
    tD = diagram_terms(kindD, ('aL', 'aR', 'bL', 'bR'), 'kD', 'mu')
    tE = diagram_terms(kindE, ('cL', 'cR', 'dL', 'dR'), 'kE', 'nu')
    exprs = []
    for (fD, chD), (fE, chE) in itertools.product(tD, tE):
        chains = chD + [conj_chain(c) for c in chE]
        fac = fD + [conj_factor(f) for f in fE]
        for c in chains:
            fac += c[3]
        chains = [(c[0], c[1], c[2], []) for c in chains]
        loops = close_loops(chains)
        for c in [c for l in loops for c in l]:
            fac += c[3]
        traces = [form_loop(l, n + 1) for n, l in enumerate(loops)]
        exprs.append('*'.join(fac + traces) if fac else '*'.join(traces))
    return exprs


def form_program(kindD, kindE):
    exprs = interference(kindD, kindE)
    lines = []
    lines.append('#-')
    lines.append('Off statistics;')
    lines.append('V p0,p1,p2,p3;')
    lines.append('I mu,nu;')
    lines.append('S m0,m1,m2,m3,s12,s13,s23,kD,kE;')
    lines.append('S aL,aR,bL,bR,cL,cR,dL,dR;')
    lines.append('S aLc,aRc,bLc,bRc,cLc,cRc,dLc,dRc;')
    lines.append('L F = ' + '\n  + '.join(exprs) + ';')
    lines.append('trace4,1;')
    lines.append('trace4,2;')
    lines.append('contract;')
    # momentum conservation; the Levi-Civita tensors of the three remaining
    # momenta vanish by antisymmetry
    lines.append('id p0 = p1+p2+p3;')
    rules = {
        'p1.p1': 'm1^2', 'p2.p2': 'm2^2', 'p3.p3': 'm3^2',
        'p1.p2': '(s12-m1^2-m2^2)/2', 'p1.p3': '(s13-m1^2-m3^2)/2',
        'p2.p3': '(s23-m2^2-m3^2)/2',
    }
    for k, v in rules.items():
        lines.append('id %s = %s;' % (k, v))
    lines.append('if (count(e_,1) > 0) exit "Levi-Civita tensor left";')
    lines.append('B aL,aR,bL,bR,aLc,aRc,bLc,bRc,cL,cR,dL,dR,cLc,cRc,dLc,dRc,kD,kE;')
    lines.append('Format nospaces;')
    lines.append('Format 255;')
    lines.append('Print +s;')
    lines.append('.end')
    return '\n'.join(lines) + '\n'


def kind_name(kind):
    return 'P%d%s' % kind


def pairs():
    """the 21 unordered pairs of diagram kinds (D <= E)"""
    return [(KINDS[a], KINDS[b]) for a in range(len(KINDS)) for b in range(a, len(KINDS))]
