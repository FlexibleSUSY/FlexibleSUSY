#!/bin/bash

# The O(alpha_b alpha_s) threshold correction to lambda depends on
# mQ3, mD3 and M3, but (up to the resummation of yb) not on mU3.  The
# formulas for degenerate masses must therefore be chosen by comparing
# mD3 (not mU3) with mQ3.
#
# This is checked with the shift of Mh from this correction, which must
# be continuous where one of the masses enters the 1% window in which
# two masses are treated as equal.

BASEDIR=$(dirname "$0")
exe="${HSSUSY_EXE:-$BASEDIR/../models/HSSUSY/run_HSSUSY.x}"
print_block="$BASEDIR/../utils/print_slha_block.awk"
template="$BASEDIR/test_HSSUSY_SUSYHD_nondegenerate.in.spc"
# The general formula is evaluated with masses shifted by up to 2%, which
# changes the shift of Mh by up to 0.4 MeV at these points.  The wrong
# conditions gave differences of 2-6 MeV.
max_diff="6e-4" # GeV

if test ! -x "$exe"; then
    echo "Error: HSSUSY spectrum generator not found: $exe"
    exit 1
fi

# prints Mh, or nothing if the point is invalid
# arguments: M3 mQ3 mU3 mD3 TwoLoopAbAs
calc_Mh() {
    {
        # drop the blocks that are set below
        awk 'tolower($1) == "block" {
                 b = toupper($2)
                 skip = b == "EXTPAR" || b ~ /^MS[QUD]2IN$/
             }
             !skip { print }' "$template"
        awk -v M3="$1" -v mQ="$2" -v mU="$3" -v mD="$4" -v abas="$5" 'BEGIN {
            print "Block FlexibleSUSY"
            print " 0 1e-8"
            print "Block EXTPAR"
            print " 0", 2000
            print " 1", 1500
            print " 2", 1800
            print " 3", M3
            print " 4", -1700
            print " 5", 2100
            print " 6", 173.34
            print " 7", 3000
            print " 8", 1000
            print " 9", 1200
            print " 25", 40
            print " 100", 2
            print " 101", 1
            print " 102", abas
            for (i = 103; i <= 105; i++) print " " i, 1
            for (i = 200; i <= 202; i++) print " " i, 0
            split("MSQ2IN MSU2IN MSD2IN", name)
            m[1] = mQ; m[2] = mU; m[3] = mD
            for (i = 1; i <= 3; i++) {
                print "Block " name[i]
                print " 1 1", 2300^2
                print " 2 2", 2300^2
                print " 3 3", m[i]^2
            }
        }'
    } | "$exe" --slha-input-file=- 2>/dev/null | \
        awk -f "$print_block" -v block=MASS | awk '$1 == 25 { print $2 }'
}

# shift of Mh by the O(alpha_b alpha_s) correction
# arguments: M3 mQ3 mU3 mD3
calc_shift() {
    awk -v on="$(calc_Mh "$@" 1)" -v off="$(calc_Mh "$@" 0)" 'BEGIN {
        if (on + 0 > 0 && off + 0 > 0) printf "%.8f\n", on - off
    }'
}

# name, then M3 mQ3 mU3 mD3 inside and outside of the 1% window
points="\
MU=MQ=M3,MD=3000 2000 2000 2000 3000  2000 2000 2015 3000
MU=MQ=M3,MD=5000 2000 2000 2000 5000  2000 2000 2015 5000
MU=MQ,MD=3000    2600 2000 2000 3000  2600 2000 2015 3000
MD=MQ=M3,MU=3000 2000 2000 3000 2000  2000 2000 3000 2015
MD=MQ,MU=3000    2600 2000 3000 2000  2600 2000 3000 2015
MD=MQ=M3=MU      2000 2000 2000 2000  2000 2000 2015 2000"

tmpdir=$(mktemp -d) || exit 1
trap 'rm -rf "$tmpdir"' EXIT

# one background job for each point
n=0
while read -r name in1 in2 in3 in4 out1 out2 out3 out4
do
    n=$((n + 1))
    {
        a=$(calc_shift "$in1" "$in2" "$in3" "$in4")
        b=$(calc_shift "$out1" "$out2" "$out3" "$out4")
        awk -v a="$a" -v b="$b" -v max="$max_diff" -v name="$name" 'BEGIN {
            d = a - b
            ok = a != "" && b != "" && d <= max && -d <= max
            printf "%-17s %14s %14s  %s\n", name, a == "" ? "-" : a, b == "" ? "-" : b, ok ? "OK" : "FAIL"
        }'
    } > "$tmpdir/$n" &
done <<< "$points"
wait

echo "Shift of Mh by the O(alpha_b alpha_s) correction in GeV"
printf "%-17s %14s %14s\n" "point" "inside" "outside"
for i in $(seq "$n"); do cat "$tmpdir/$i"; done > "$tmpdir/all"
cat "$tmpdir/all"

echo ""

if [ "$(grep -c ' OK$' "$tmpdir/all")" -eq "$n" ]; then
    echo "Test result: OK"
    exit 0
fi

echo "Test result: FAIL"
exit 1
