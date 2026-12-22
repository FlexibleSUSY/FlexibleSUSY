#!/bin/sh

# Checks that a kinematically closed decay into quarks still gives the
# tree-level coupling to HiggsTools and Lilith: in the type II THDM
# with a pseudoscalar lighter than 2 m_b, the normalized A-b-b coupling
# must be present and equal the A-tau-tau one (both tan(beta)).

BASEDIR=$(dirname $0)
FSCONFIG="$BASEDIR/../flexiblesusy-config"
EXE="${BASEDIR}/../models/THDMII/run_THDMII.x"
SLHA_IN="${BASEDIR}/../models/THDMII/LesHouches.in.THDMII"
SLHA_OUT="${BASEDIR}/test_THDMII_closed_channel_couplings.out.spc"
print_block="$BASEDIR/../utils/print_slha_block.awk"

[ "$("$FSCONFIG" --with-THDMII)" = yes ] && [ -x "${EXE}" ] || {
    echo "Error: THDMII needs to be build!"
    exit 1
}

# the decays need Collier or LoopTools
if "$FSCONFIG" --loopfunclibs | grep -q collier; then
    loop_library=1
elif [ "$("$FSCONFIG" --enable-looptools)" = yes ]; then
    loop_library=2
else
    echo "Skipping test: neither Collier nor LoopTools is enabled."
    exit 0
fi

# m_A = 7.1 GeV < 2 m_b
{ cat "${SLHA_IN}"
  cat <<EOF
Block MINPAR
    4   -2         # Lambda4IN
    5   0.1535     # Lambda5IN
Block FlexibleSUSY
   31   ${loop_library}   # loop library
Block FlexibleDecay
    0   1          # calculate decays
    6   1          # calculate Higgs effc normalized to SM
EOF
} | "${EXE}" --slha-input-file=- --slha-output-file="${SLHA_OUT}"

[ $? = 0 ] || {
    echo "Error: the spectrum generator failed!"
    exit 1
}

mA=$(awk -f "$print_block" -v block=MASS "${SLHA_OUT}" | awk '{ if ($1 == 36) print $2 }')
effc=$(awk -f "$print_block" -v block=IMNORMALIZEDEFFHIGGSCOUPLINGS "${SLHA_OUT}")
cb=$(echo "$effc" | awk '{ if ($1 == 36 && $2 == -5 && $3 == 5) print $4 }')
ctau=$(echo "$effc" | awk '{ if ($1 == 36 && $2 == -15 && $3 == 15) print $4 }')

echo "m_A = $mA, c_b = $cb, c_tau = $ctau"

[ -n "$mA" ] && awk -v m="$mA" 'BEGIN { exit !(m > 0 && m < 8) }' || {
    echo "Error: m_A = $mA is not below the b bbar threshold!"
    exit 1
}

[ -n "$cb" ] && [ -n "$ctau" ] || {
    echo "Error: normalized A-b-b or A-tau-tau coupling missing!"
    exit 1
}

# |c_b| = |c_tau| = tan(beta) up to corrections well below 1%
# in the THDM-II, both couplings are tan(beta) times the SM ones, with the
# same sign
awk -v b="$cb" -v t="$ctau" 'BEGIN {
   exit !(t > 0 && (b/t - 1)^2 < 1e-4)
}' || {
    echo "Error: c_b = $cb differs from c_tau = $ctau!"
    exit 1
}

echo "Test passed."
