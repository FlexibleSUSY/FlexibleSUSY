#!/bin/bash

# The parameter points
#
#    (M1, M2, M3, mu, At, Ab, Atau)  and  -(M1, M2, M3, mu, At, Ab, Atau)
#
# are related by an R rotation, so HSSUSY must give the same Higgs mass
# for them.  This is checked for each of the formulas used in the limits
# where |M3| is close to the stop masses and/or to the matching scale,
# and for the terms for the uncertainty estimate.

BASEDIR=$(dirname "$0")
exe="${HSSUSY_EXE:-$BASEDIR/../models/HSSUSY/run_HSSUSY.x}"
print_block="$BASEDIR/../utils/print_slha_block.awk"
template="$BASEDIR/test_HSSUSY_SUSYHD_nondegenerate.in.spc"
max_diff="1e-5" # GeV

if test ! -x "$exe"; then
    echo "Error: HSSUSY spectrum generator not found: $exe"
    exit 1
fi

# prints Mh, or nothing if the point is invalid
# arguments: sign MSUSY M3 mQ3 mU3 mD3 LambdaLoopOrder DeltaYt DeltaOS
calc_Mh() {
    {
        # drop the blocks that are set below
        awk 'tolower($1) == "block" {
                 b = toupper($2)
                 skip = b == "EXTPAR" || b ~ /^MS[QUD]2IN$/
             }
             !skip { print }' "$template"
        awk -v s="$1" -v MS="$2" -v M3="$3" -v mQ="$4" -v mU="$5" -v mD="$6" \
            -v loops="$7" -v dYt="$8" -v dOS="$9" 'BEGIN {
            print "Block FlexibleSUSY"
            print " 0 1e-8"
            print "Block EXTPAR"
            print " 0", MS
            print " 1", s*1500
            print " 2", s*1800
            print " 3", s*M3
            print " 4", s*1700
            print " 5", 2100
            print " 6", 173.34
            print " 7", s*3000
            print " 8", s*1000
            print " 9", s*1200
            print " 25", 20
            print " 100", loops
            for (i = 101; i <= 105; i++) print " " i, 1
            print " 200", 0
            print " 201", dYt
            print " 202", dOS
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

points="\
MQ=MU=M3=MSUSY 2000 2000 2000 2000 2200
MQ=MU=M3       2500 2000 2000 2000 2200
MQ=M3          2000 2000 2000 2400 2200
MU=M3          2000 2000 2400 2000 2200
MQ=MU          2000 2500 2000 2000 2200
MD=M3          2000 2200 2000 2400 2200
general        2000 2600 2000 2400 2200"

# LambdaLoopOrder, DeltaYt, DeltaOS
settings="\
1 0 0
2 0 0
1 1 0
2 1 0
2 0 1"

# compares Mh for both signs for all settings, arguments: name MSUSY M3 mQ3 mU3 mD3
check_point() {
    local name="$1" loops dYt dOS args Mh_pos Mh_neg
    shift

    while read -r loops dYt dOS
    do
        args=("$@" "$loops" "$dYt" "$dOS")
        Mh_pos=$(calc_Mh 1 "${args[@]}")
        Mh_neg=$(calc_Mh -1 "${args[@]}")

        awk -v a="$Mh_pos" -v b="$Mh_neg" -v max="$max_diff" \
            -v label="$(printf "%-15s %5s %4s %4s" "$name" "$loops" "$dYt" "$dOS")" 'BEGIN {
            d = a - b
            ok = a + 0 > 0 && b + 0 > 0 && d <= max && -d <= max
            printf "%s %14s %14s  %s\n", label, a == "" ? "-" : a, b == "" ? "-" : b, ok ? "OK" : "FAIL"
        }'
    done <<< "$settings"
}

tmpdir=$(mktemp -d) || exit 1
trap 'rm -rf "$tmpdir"' EXIT

# one background job for each point
n=0
while read -r -a point
do
    n=$((n + 1))
    check_point "${point[@]}" > "$tmpdir/$n" &
done <<< "$points"
wait

printf "%-15s %5s %4s %4s %14s %14s\n" "point" loops dYt dOS "Mh(M3 > 0)" "Mh(M3 < 0)"
for i in $(seq "$n"); do cat "$tmpdir/$i"; done > "$tmpdir/all"
cat "$tmpdir/all"

error=0
[ "$(grep -c ' OK$' "$tmpdir/all")" -eq $((n * $(wc -l <<< "$settings"))) ] || error=1

echo ""

if [ "$error" -eq 0 ]; then
    echo "Test result: OK"
else
    echo "Test result: FAIL"
fi

exit $error
