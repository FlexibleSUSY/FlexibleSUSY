#!/bin/sh

# Tests CHECK_EQUAL_FRACTION of test.sh

BASEDIR=$(dirname "$0")
# shellcheck source=test.sh
. "$BASEDIR/test.sh"

errors=0

# check <expected exit status> <num1> <num2> <fraction>
check() {
    # in a subshell, because CHECK_EQUAL_FRACTION exits if an argument is empty
    (CHECK_EQUAL_FRACTION "$2" "$3" "$4") > /dev/null 2>&1
    status=$?
    if [ "$status" -ne "$1" ]; then
        echo "FAIL: CHECK_EQUAL_FRACTION '$2' '$3' '$4' returned $status, expected $1"
        errors=$((errors + 1))
    fi
}

check 0 1 1 0
check 0 125.0 125.1 0.001
check 1 125.0 125.2 0.001
check 0 1.25E+02 125 1e-10
check 0 -1e3 -1000.1 1e-3
check 1 -1 1 0.1
check 0 0 0 1e-5
check 1 0 1e-30 1e-5
check 0 1 1.00001 1.1e-5
check 1 1 1.00001 0.9e-5

# numbers below the precision of bc's fixed-point arithmetic
check 0 2.37376E-12 2.37377E-12 1e-5
check 1 2.37376E-12 2.37406E-12 1e-5
check 1 2.37376E-12 2.37346E-12 1e-5
check 1 1e-20 2e-20 1e-5
check 0 1e-20 1.000001e-20 1e-5

# not a number
check 1 "" 1 0.1
check 1 - 1 0.1
check 1 "1 1" 1 0.1
check 1 1 nan 0.1
check 1 nan nan 0.1
check 1 inf inf 0.1
check 1 abc abc 0.1

if [ $errors -eq 0 ]; then
    echo "Test status: OK"
else
    echo "Test status: FAIL"
fi

exit $errors
