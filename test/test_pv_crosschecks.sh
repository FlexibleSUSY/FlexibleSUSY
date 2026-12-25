#!/bin/sh

exit_code=0
points="test_pv_crosschecks.points"

cd test || exit 1

trap 'rm -f "$points"' EXIT

# The points are written to a file, not piped, because the exit status of
# the generator would be lost in a pipe.  The checking programs require
# the full number of points.
./test_pv_fflite.x > "$points" || {
    echo "Error: test_pv_fflite.x failed to generate the points"
    exit 1
}

./test_pv_looptools.x --log_level=test_suite < "$points" ||
    exit_code=1

./test_pv_softsusy.x  --log_level=test_suite < "$points" ||
    exit_code=1

exit "$exit_code"
