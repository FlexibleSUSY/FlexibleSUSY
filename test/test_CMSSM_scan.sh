#!/bin/sh

# Checks the table written by scan_CMSSM.x: each point must be one line
# with three columns (input, Higgs mass, error flag), followed by the
# problems and warnings as one comment.  The second and further problems
# used to be written on separate, uncommented lines (bug 273).

BASEDIR=$(dirname $0)
scan_exe="$BASEDIR/../models/CMSSM/scan_CMSSM.x"

if test ! -x "$scan_exe"; then
    echo "Error: scan program not found: $scan_exe"
    exit 1
fi

# points with several problems (running tachyons, no EWSB)
output=$("$scan_exe" --TanBeta=10 --SignMu=1 --m12=300 --Azero=-3000 2>/dev/null)
status=$?

echo "$output"

failed=0

if test $status -ne 0; then
    echo "Error: scan_CMSSM.x exited with status $status"
    failed=1
fi

# every line is a comment or a point: 3 columns, then optionally '#'
bad_lines=$(echo "$output" | awk '
    /^#/ { next }
    {
        line = $0
        sub(/#.*/, "", line)
        if (split(line, f, " ") != 3 || (f[3] != 0 && f[3] != 1)) print
    }')

if test -n "$bad_lines"; then
    echo "Error: lines that are neither a comment nor a point:"
    echo "$bad_lines"
    failed=1
fi

points=$(echo "$output" | grep -vc '^#')
if test "$points" -ne 10; then
    echo "Error: expected 10 points, found $points"
    failed=1
fi

# the point must have more than one problem, joined in one comment
if ! echo "$output" | grep -v '^#' | grep -q '#.*; '; then
    echo "Error: no point with several problems; the test doesn't test anything"
    failed=1
fi

if test $failed -ne 0; then
    echo "Test status: FAIL"
    exit 1
fi

echo "Test status: OK"
