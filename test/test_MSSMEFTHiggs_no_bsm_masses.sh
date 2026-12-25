#!/bin/sh

# Checks that masses and mixing matrices of the BSM particles that
# weren't calculated (FlexibleSUSY[23] = 0) are left out of the SLHA
# output.  The CP-even Higgs masses are written, as they are calculated
# nevertheless: the light one in the SM (FlexibleEFTHiggs), the heavy one
# for the prediction of MW.  The others used to be written as zero.

BASEDIR=$(dirname $0)

exe="$BASEDIR/../models/MSSMEFTHiggs/run_MSSMEFTHiggs.x"
example="$BASEDIR/../model_files/MSSMEFTHiggs/LesHouches.in.MSSMEFTHiggs"
input="$BASEDIR/test_MSSMEFTHiggs_no_bsm_masses.in.spc"
output="$BASEDIR/test_MSSMEFTHiggs_no_bsm_masses.out.spc"

if test ! -x "$exe"; then
    echo "Error: MSSMEFTHiggs spectrum generator not found: $exe"
    exit 1
fi

failed=0

# check <description> <found> <expected>
check() {
    if test "$2" = "$3"; then
        echo "OK: $1: $2"
    else
        echo "Error: $1: $2 (expected: $3)"
        failed=1
    fi
}

# run <calculate SM masses> <calculate BSM masses>
run() {
    # the decays (FlexibleDecay[0]) would switch on all pole masses
    awk -v sm="$1" -v bsm="$2" \
        '/^Block/ { block = $2 }
         block == "FlexibleSUSY"  && $1 == 3  { $2 = sm }
         block == "FlexibleSUSY"  && $1 == 23 { $2 = bsm }
         block == "FlexibleDecay" && $1 == 0  { $2 = 0 }
         /^Block/ { print; next }
         { print "  " $0 }' "$example" > "$input"

    rm -f "$output"
    "$exe" --slha-input-file="$input" --slha-output-file="$output" > /dev/null 2>&1

    if test $? -ne 0 || test ! -s "$output"; then
        echo "Error: the spectrum generator failed"
        failed=1
    fi

    echo "=== FlexibleSUSY[3] = $1, FlexibleSUSY[23] = $2"
}

# PDG numbers in the MASS block, sorted
masses() {
    awk '/^Block/ { b = ($2 == "MASS"); next }
         b && $1 ~ /^[0-9]+$/ { print $1 }' "$output" | sort -n | xargs
}

# number of BSM particles with zero mass
zero_masses() {
    awk '/^Block/ { b = ($2 == "MASS"); next }
         b && $1 > 24 && $2 + 0 == 0 { n++ }
         END { print n + 0 }' "$output"
}

# number of blocks with the given names
blocks() {
    grep -c -E "^Block ($1) *(#.*)?\$" "$output"
}

bsm_blocks="NMIX|UMIX|VMIX|USQMIX|DSQMIX|SELMIX|SNUMIX|SCALARMIX|PSEUDOSCALARMIX|CHARGEMIX"
sm_blocks="UELMIX|UERMIX|UDLMIX|UDRMIX|UULMIX|UURMIX"
sm_masses="1 2 3 4 5 6 11 12 13 14 15 16 21 22 23 24"

run 0 0
check "masses" "$(masses)" "24 25 35"
check "zero BSM masses" "$(zero_masses)" 0
check "BSM mixing matrices" "$(blocks "$bsm_blocks")" 0
check "SM mixing matrices" "$(blocks "$sm_blocks")" 0

run 1 0
check "masses" "$(masses)" "$sm_masses 25 35"
check "zero BSM masses" "$(zero_masses)" 0
check "BSM mixing matrices" "$(blocks "$bsm_blocks")" 0
check "SM mixing matrices" "$(blocks "$sm_blocks")" 6

run 1 1
check "number of masses" "$(masses | wc -w | xargs)" 48
check "zero BSM masses" "$(zero_masses)" 0
check "BSM mixing matrices" "$(blocks "$bsm_blocks")" 10
check "SM mixing matrices" "$(blocks "$sm_blocks")" 6

if test $failed -ne 0; then
    echo "Test status: FAIL"
    exit 1
fi

echo "Test status: OK"
