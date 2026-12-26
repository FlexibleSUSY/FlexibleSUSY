#!/bin/sh

# Runs the CMSSM spectrum generator in valgrind and fails if there is a
# memory leak or an invalid memory access.

# directory of this script
BASEDIR=$(dirname "$0")

CMSSM_EXE="$BASEDIR/../models/CMSSM/run_CMSSM.x"
CMSSM_INPUT="$BASEDIR/../model_files/CMSSM/LesHouches.in.CMSSM"
CMSSM_OUTPUT="$BASEDIR/LesHouches.out.CMSSM_memory_leaks"
VALGRIND_OUTPUT="${BASEDIR}/test_CMSSM_memory_leaks.valgrind.out"

# exit code of valgrind if it finds an error, different from the exit
# codes of the spectrum generator
VALGRIND_ERROR=99

if ! command -v valgrind > /dev/null; then
    echo "Test result: SKIPPED (valgrind not found)"
    exit 0
fi

if test ! -x "$CMSSM_EXE"; then
    echo "Error: CMSSM spectrum generator not found: $CMSSM_EXE"
    exit 1
fi

if test ! -f "$CMSSM_INPUT"; then
    echo "Error: CMSSM SLHA input file not found: $CMSSM_INPUT"
    exit 1
fi

# Without --leak-check=full valgrind doesn't count leaks as errors.
valgrind \
    --leak-check=full \
    --errors-for-leak-kinds=definite,indirect \
    --error-exitcode=${VALGRIND_ERROR} \
    --log-file="${VALGRIND_OUTPUT}" \
    "${CMSSM_EXE}" \
    --slha-input-file="${CMSSM_INPUT}" \
    --slha-output-file="${CMSSM_OUTPUT}"

exit_code="$?"

echo "Valgrind log file: ${VALGRIND_OUTPUT}"
echo ""
cat "${VALGRIND_OUTPUT}"
echo ""

if test ${exit_code} -eq 0 ; then
    echo "Test result: OK"
    echo "There are no memory leaks or invalid memory accesses."
elif test ${exit_code} -eq ${VALGRIND_ERROR} ; then
    echo "Test result: FAIL"
    echo "There is a memory leak or an invalid memory access!"
else
    echo "Test result: FAIL"
    echo "The spectrum generator or valgrind failed with exit code ${exit_code}."
fi

exit ${exit_code}
