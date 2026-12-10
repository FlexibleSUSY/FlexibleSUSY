#!/bin/sh

# Checks that a failure in the determination of the SM(5) parameters
# from the SLHA input (here: no convergence for alpha_s(MZ) = 30) is
# reported as a problem with a non-zero exit status.  It used to give an
# all-zero spectrum, no problem in SPINFO and exit status 0.

BASEDIR=$(dirname $0)

exe="$BASEDIR/../models/CMSSM/run_CMSSM.x"
input="$BASEDIR/test_CMSSM_sm_input_error.in.spc"
output="$BASEDIR/test_CMSSM_sm_input_error.out.spc"

if test ! -x "$exe"; then
    echo "Error: CMSSM spectrum generator not found: $exe"
    exit 1
fi

awk '/^Block SMINPUTS/ { b = 1; print; next }
     /^Block/ { b = 0 }
     b && $1 == 3 { print "    3   30   # alpha_s(MZ) SM MSbar"; next }
     { print }' "$BASEDIR/../model_files/CMSSM/LesHouches.in.CMSSM" > "$input"

"$exe" --slha-input-file="$input" --slha-output-file="$output" > /dev/null 2>&1
status=$?

problem=$(awk '/^Block SPINFO/ { b = 1; next }
               /^Block/ { b = 0 }
               b && $1 == 4' "$output")

echo "exit status: $status"
echo "problems: $problem"

if test $status -eq 0 || test -z "$problem"; then
    echo "Test status: FAIL"
    exit 1
fi

echo "Test status: OK"
