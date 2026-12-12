#!/bin/sh

# Checks the threshold correction to the running muon mass at the low
# scale in ScalarLeptoquarks.  The S1 leptoquark with the couplings
# lamL(3,2) = lamR(3,2) = x to the top quark and the muon gives the
# muon a 1-loop mass ~ x^2 m_t, which isn't proportional to the muon
# Yukawa coupling.  The calculated muon pole mass must stay close to
# its value for x = 0, also when the loop contribution exceeds the muon
# mass (x = 0.1), where the muon Yukawa coupling changes its sign.

BASEDIR=$(dirname $0)
print_block="${BASEDIR}/../utils/print_slha_block.awk"

input="$BASEDIR/../models/ScalarLeptoquarks/LesHouches.in.ScalarLeptoquarks"
exe="$BASEDIR/../models/ScalarLeptoquarks/run_ScalarLeptoquarks.x"
tmp_in="$BASEDIR/test_ScalarLeptoquarks_lepton_mass.in.spc"
tmp_out="$BASEDIR/test_ScalarLeptoquarks_lepton_mass.out.spc"

# maximum relative deviation from the muon pole mass for x = 0: the
# 2-loop QED corrections to the leptoquark contribution B, about
# 2.5% of B/m_mu, are missing (B ~ 1.4 m_mu for x = 0.1)
rel_tol=0.05

if test ! -x "$exe"; then
    echo "Error: ScalarLeptoquarks spectrum generator not found: $exe"
    exit 1
fi

# prints the muon pole mass for lamL(3,2) = lamR(3,2) = $1, all other
# lamL and lamR set to 0, with the SM pole masses calculated at Q = MZ
muon_pole_mass() {
    awk -v x="$1" '
        /^[Bb]lock/ { blk = toupper($2) }
        blk == "FLEXIBLESUSY" && $1 == 3 { $2 = 1 }
        blk == "FLEXIBLESUSY" && $1 == 15 { print; print "   17   91.1887"; next }
        (blk == "LAMLIN" || blk == "LAMRIN") && $1 ~ /^[0-9]$/ && $2 ~ /^[0-9]$/ {
            $3 = ($1 == 3 && $2 == 2) ? x : 0
        }
        { print }' "$input" > "$tmp_in"

    rm -f "$tmp_out"
    "$exe" --slha-input-file="$tmp_in" --slha-output-file="$tmp_out" > /dev/null 2>&1

    if awk -f "$print_block" -v block=SPINFO "$tmp_out" | awk '$1 == 4 { found = 1 } END { exit !found }'; then
        echo "Error: no valid spectrum for x = $1:" >&2
        awk -f "$print_block" -v block=SPINFO "$tmp_out" >&2
        return 1
    fi

    awk -f "$print_block" -v block=MASS "$tmp_out" | awk '$1 == 13 { print $2 }'
}

m0=$(muon_pole_mass 0) || exit 1
echo "muon pole mass for x = 0: $m0"

status=0

for x in 0.06 0.1; do
    m=$(muon_pole_mass $x) || { status=1; continue; }
    if awk -v m="$m" -v m0="$m0" -v tol="$rel_tol" \
           'BEGIN { d = (m - m0)/m0; if (d < 0) d = -d; exit !(m != "" && d < tol) }'; then
        echo "muon pole mass for x = $x: $m (OK)"
    else
        echo "Error: muon pole mass for x = $x: $m differs from $m0 by more than $rel_tol (relative)"
        status=1
    fi
done

rm -f "$tmp_in" "$tmp_out"

if test $status -ne 0; then
    echo "Test status: FAIL"
else
    echo "Test status: OK"
fi

exit $status
