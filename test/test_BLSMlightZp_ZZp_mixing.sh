#!/bin/sh

# Check that Z pole mass is close to running Z mass

BASEDIR=$(dirname $0)
# shellcheck source=test.sh
. "$BASEDIR/test.sh"

blsm_input="$BASEDIR/../models/BLSMlightZp/LesHouches.in.BLSMlightZp"
blsm_output="$BASEDIR/test_BLSMlightZp_ZZp_mixing.out.spc"
blsm_exe="$BASEDIR/../models/BLSMlightZp/run_BLSMlightZp.x"

if test ! -x "$blsm_exe"; then
    echo "Error: BLSM spectrum generator not found: $blsm_exe"
    exit 1
fi

echo -n "running BLSM point ... "
run_sg "$blsm_exe" "$blsm_input" "$blsm_output" || exit 1
echo "done"
echo "BLSM SLHA input file:  $blsm_input"
echo "BLSM SLHA output file: $blsm_output"

MZin=$(slha_entry "$blsm_output" SMINPUTS 4)
MZ=$(slha_entry "$blsm_output" MASS 23)
MZp=$(slha_entry "$blsm_output" MASS 31)

echo ""
echo "input MZ       = $MZin"
echo "calculated MZ  = $MZ"
echo "calculated MZp = $MZp"
echo ""

for m in "$MZin" "$MZ" "$MZp"; do
    is_number "$m" || {
        echo "Error: mass is not a number: '$m'"
        echo "Test status: FAIL"
        exit 1
    }
done

# distances of the pole masses from the input value
diff_MZ=$(awk -v a="$MZ" -v b="$MZin" 'BEGIN { d = a - b; print (d < 0 ? -d : d) }')
diff_MZp=$(awk -v a="$MZp" -v b="$MZin" 'BEGIN { d = a - b; print (d < 0 ? -d : d) }')

if check_less "|MZ - MZ(input)| < |MZp - MZ(input)|" "$diff_MZ" "$diff_MZp"; then
    echo "Test status: OK"
else
    echo "Error: mass of Z' (${MZp})"
    echo "   is closer to input value ${MZin}"
    echo "   than calculated pole mass of Z ($MZ)"
    echo "Test status: FAIL"
    exit 1
fi

exit 0
