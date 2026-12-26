#!/bin/bash

# Tests the shifts of Mh from the terms for the uncertainty estimate of
# HSSUSY, Qmatch (EXTPAR[203]) and DeltaYt (EXTPAR[201]):
#
# 1. The shift from Qmatch with LambdaLoopOrder = 2 is small without stop
#    mixing, and it is a smooth function of mU3 where the stop masses are
#    nearly equal (the 2-loop corrections are 0/0 there).
# 2. The shift from DeltaYt is continuous in M3 at the border between the
#    formulas for degenerate and general masses.

BASEDIR=$(dirname "$0")
exe="${HSSUSY_EXE:-$BASEDIR/../models/HSSUSY/run_HSSUSY.x}"
print_block="$BASEDIR/../utils/print_slha_block.awk"
template="$BASEDIR/../model_files/HSSUSY/LesHouches.in.HSSUSY"

if test ! -x "$exe"; then
    echo "Error: HSSUSY spectrum generator not found: $exe"
    exit 1
fi

# prints Mh; arguments: At M3 mU3 Qmatch DeltaYt
calc_Mh() {
    {
        cat "$template"
        cat <<EOF
Block FlexibleSUSY
    0  1e-8
Block EXTPAR
    3  $2
    7  $1
  100  2
  201  $5
  203  $4
Block MSU2IN
  3 3  $(awk -v m="$3" 'BEGIN { printf "%.10e", m*m }')
EOF
    } | "$exe" --slha-input-file=- 2>/dev/null | \
        awk -f "$print_block" -v block=MASS | awk '$1 == 25 { print $2 }'
}

# name, At M3 mU3 Qmatch DeltaYt, minimum and maximum of the shift of Mh
points="\
Xt=0,Q=MS/2          100 2000 2000 1000 0 -0.01  0.01
Xt=0,Q=2MS           100 2000 2000 4000 0 -0.01  0.01
Xt=2.45,Q=2MS       4998 2000 1960 4000 0 -0.28 -0.20
Xt=2.45,Q=2MS       4998 2000 1982 4000 0 -0.28 -0.20
Xt=2.45,Q=2MS       4998 2000 1990 4000 0 -0.28 -0.20
Xt=2.45,Q=2MS       4998 2000 2000 4000 0 -0.28 -0.20
Xt=2.45,Q=MS/2      4998 2000 2000 1000 0  0.20  0.28
Xt=-2,M3=2019      -3900 2019 2000    0 1  0.06  0.10
Xt=-2,M3=2021      -3900 2021 2000    0 1  0.06  0.10"

tmpdir=$(mktemp -d) || exit 1
trap 'rm -rf "$tmpdir"' EXIT

# one background job for each point
n=0
while read -r name At M3 mU Qmatch DeltaYt min max
do
    n=$((n + 1))
    {
        a=$(calc_Mh "$At" "$M3" "$mU" "$Qmatch" "$DeltaYt")
        b=$(calc_Mh "$At" "$M3" "$mU" 0 0)
        awk -v a="$a" -v b="$b" -v min="$min" -v max="$max" -v name="$name,mU3=$mU" 'BEGIN {
            ok = a + 0 > 0 && b + 0 > 0 && a - b >= min && a - b <= max
            printf "%-24s %9.4f  [%5.2f, %5.2f]  %s\n", name, a - b, min, max, ok ? "OK" : "FAIL"
        }'
    } > "$tmpdir/$n" &
done <<< "$points"
wait

echo "Shift of Mh in GeV and allowed interval"
for i in $(seq "$n"); do cat "$tmpdir/$i"; done > "$tmpdir/all"
cat "$tmpdir/all"

echo ""

if [ "$(grep -c ' OK$' "$tmpdir/all")" -eq "$n" ]; then
    echo "Test result: OK"
    exit 0
fi

echo "Test result: FAIL"
exit 1
