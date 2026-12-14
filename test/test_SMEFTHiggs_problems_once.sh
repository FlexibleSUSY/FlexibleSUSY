#!/bin/sh

# Checks that a FlexibleEFTHiggs model reports each problem only once in
# SPINFO.  Errors of the SM input parameters (here: alpha_s(MZ) = 3,
# non-perturbative running, and alpha_s(MZ) = 30, no convergence) used
# to be flagged in both the BSM model and the EFT, and so listed twice.

BASEDIR=$(dirname $0)

exe="$BASEDIR/../models/SMEFTHiggs/run_SMEFTHiggs.x"
input="$BASEDIR/test_SMEFTHiggs_problems_once.in.spc"
output="$BASEDIR/test_SMEFTHiggs_problems_once.out.spc"

if test ! -x "$exe"; then
    echo "Error: SMEFTHiggs spectrum generator not found: $exe"
    exit 1
fi

failed=0

for alpha_s in 3 30; do
    awk -v as="$alpha_s" \
        '/^Block SMINPUTS/ { b = 1; print; next }
         /^Block/ { b = 0 }
         b && $1 == 3 { print "    3   " as "   # alpha_s(MZ) SM MSbar"; next }
         { print }' "$BASEDIR/../model_files/SMEFTHiggs/LesHouches.in.SMEFTHiggs" > "$input"

    rm -f "$output"
    "$exe" --slha-input-file="$input" --slha-output-file="$output" > /dev/null 2>&1

    problems=$(awk '/^Block SPINFO/ { b = 1; next }
                    /^Block/ { b = 0 }
                    b && $1 == 4' "$output")
    duplicates=$(echo "$problems" | sort | uniq -d)

    echo "alpha_s(MZ) = $alpha_s, problems:"
    echo "$problems"

    if test -z "$problems"; then
        echo "Error: no problem in SPINFO"
        failed=1
    fi
    if test -n "$duplicates"; then
        echo "Error: problems listed more than once:"
        echo "$duplicates"
        failed=1
    fi
done

if test $failed -ne 0; then
    echo "Test status: FAIL"
    exit 1
fi

echo "Test status: OK"
