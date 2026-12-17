#!/bin/sh

# Checks the MASS block of a model with M_W as input
# (FSWeakMixingAngleInput = FSMassW) and a Z' that mixes with the Z,
# when the SM pole masses aren't calculated (FlexibleSUSY[3] = 0):
# MASS 24 must hold the input M_W (it was 0), and the Z and the photon
# must not be written (MASS 23 was 0), as in models without a Z'.

BASEDIR=$(dirname $0)
print_block="${BASEDIR}/../utils/print_slha_block.awk"

exe="$BASEDIR/../models/BLSMlightZp/run_BLSMlightZp.x"
input_orig="$BASEDIR/../models/BLSMlightZp/LesHouches.in.BLSMlightZp"
input="$BASEDIR/test_BLSMlightZp_sm_masses_off.in.spc"
output="$BASEDIR/test_BLSMlightZp_sm_masses_off.out.spc"

MW_input=80.4

if test ! -x "$exe"; then
    echo "Error: BLSMlightZp spectrum generator not found: $exe"
    exit 1
fi

# FlexibleSUSY[3] = 0 (no SM pole masses), SMINPUTS[9] = M_W
awk -v mw="$MW_input" '
/^[Bb][Ll][Oo][Cc][Kk]/ { block = toupper($2) }
block == "FLEXIBLESUSY" && $1 == "3" { print "    3   0"; next }
block == "SMINPUTS" && $1 == "9" { next }
{ print }
/^[Bb][Ll][Oo][Cc][Kk][ \t]+[Ss][Mm][Ii][Nn][Pp][Uu][Tt][Ss]/ { print "    9   " mw }
' "$input_orig" > "$input"

rm -f "$output"
"$exe" --slha-input-file="$input" --slha-output-file="$output" > /dev/null 2>&1

mass_entry() {
    awk -f "$print_block" -v block=MASS "$output" | awk -v e="$1" '{ if ($1 == e) print $2 }'
}

MW=$(mass_entry 24)
MZ=$(mass_entry 23)
MA=$(mass_entry 22)
MZp=$(mass_entry 31)

echo "MASS 24 (W)  = $MW (input: $MW_input)"
echo "MASS 23 (Z)  = $MZ (expected: not written)"
echo "MASS 22 (A)  = $MA (expected: not written)"
echo "MASS 31 (Z') = $MZp"

error=0

if ! awk -v a="$MW" -v b="$MW_input" 'BEGIN { d = a - b; if (d < 0) d = -d; exit !(a != "" && d <= 1e-10 * b) }'; then
    echo "Error: MASS 24 = '$MW' differs from the input M_W = $MW_input"
    error=1
fi

if test -n "$MZ" || test -n "$MA"; then
    echo "Error: Z or photon mass written although the SM pole masses are off"
    error=1
fi

if test -z "$MZp"; then
    echo "Error: Z' mass not written"
    error=1
fi

if test $error -ne 0; then
    echo "Test status: FAIL"
    exit 1
fi

echo "Test status: OK"
exit 0
