#!/bin/sh

# For a point with an invalid spectrum (here: a Higgs tachyon), the decays
# aren't calculated, and run_SM.x and run_cmd_line_SM.x must not write DECAY blocks with a total
# width of 0 (bug 403).  run_SM.x writes the unitarity constraints only
# with the observables, FlexibleSUSY[15] = 1 (bug 428).

BASEDIR=$(dirname "$0")
# shellcheck source=test.sh
. "$BASEDIR/test.sh"

sm_input="$BASEDIR/../models/SM/LesHouches.in.SM"
sm_exe="$BASEDIR/../models/SM/run_SM.x"
cmd_line_exe="$BASEDIR/../models/SM/run_cmd_line_SM.x"
input="$BASEDIR/test_SM_invalid_point_output.in.spc"
output="$BASEDIR/test_SM_invalid_point_output.out.spc"
errors=0

for exe in "$sm_exe" "$cmd_line_exe"; do
    if test ! -x "$exe"; then
        echo "Error: SM spectrum generator not found: $exe"
        exit 1
    fi
done

# run_point <Lambda(Qin)> <force output> [<calculate observables>]
run_point() {
    {
        cat "$sm_input"
        printf 'Block MINPAR\n    1   %s\nBlock FlexibleSUSY\n   12   %s\n   15   %s\n' "$1" "$2" "${3:-0}"
    } > "$input"
    rm -f "$output"
    # the exit status is non-zero for an invalid point
    "$sm_exe" --slha-input-file="$input" --slha-output-file="$output" > /dev/null 2>&1
    if test ! -s "$output"; then
        echo "Error: no output for Lambda = $1, force output = $2"
        exit 1
    fi
}

# expect <yes|no> <pattern> <description>
expect() {
    if grep -q "$2" "$output"; then found=yes; else found=no; fi
    if test "$found" = "$1"; then
        echo "OK: $3"
    else
        echo "Error: $3: expected $1, found $found"
        errors=1
    fi
}

run_point 0.192 0
expect no  "tachyon"        "valid point: tachyon"
expect yes "^Block MASS"    "valid point: MASS"
expect yes "^Block DCINFO"  "valid point: DCINFO"
expect yes "^DECAY"         "valid point: DECAY"
expect no  "^Block FlexibleSUSYUnitarity" "valid point, no observables: unitarity"

run_point 0.192 0 1
expect yes "^Block FlexibleSUSYUnitarity" "valid point, observables: unitarity"

run_point -0.1 0 1
expect no  "^Block FlexibleSUSYUnitarity" "tachyon, observables: unitarity"

run_point -0.1 0
expect yes "tachyon"        "tachyon: problem listed"
expect no  "^Block MASS"    "tachyon: MASS"
expect no  "^Block DCINFO"  "tachyon: DCINFO"
expect no  "^DECAY"         "tachyon: DECAY"

run_point -0.1 1
expect yes "tachyon"        "tachyon, forced output: problem listed"
expect yes "^Block MASS"    "tachyon, forced output: MASS"
expect yes "^Block DCINFO"  "tachyon, forced output: DCINFO"

# the exit status is non-zero for an invalid point
"$cmd_line_exe" --LambdaIN=0.192 --Qin=1000 --QEWSB=173.34 > "$output" 2>/dev/null
expect yes "^Block MASS"    "command line, valid point: MASS"
expect yes "^DECAY"         "command line, valid point: DECAY"

"$cmd_line_exe" --LambdaIN=-0.1 --Qin=1000 --QEWSB=173.34 > "$output" 2>/dev/null
expect yes "tachyon"        "command line, tachyon: problem listed"
expect no  "^Block MASS"    "command line, tachyon: MASS"
expect no  "^Block DCINFO"  "command line, tachyon: DCINFO"
expect no  "^DECAY"         "command line, tachyon: DECAY"

if test $errors -eq 0; then
    echo "Test status: OK"
else
    echo "Test status: FAIL"
fi

exit $errors
