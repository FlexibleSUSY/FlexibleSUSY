#!/bin/sh

# Tests utils/numdiff.sh: tolerances, option syntax, reported
# differences and exit status.  If the numdiff program is installed,
# its exit status is compared with the one of numdiff.sh for each case
# that both understand.

BASEDIR=$(dirname "$0")
numdiff_cmd="$BASEDIR/../utils/numdiff.sh"
tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/test_numdiff.XXXXXX") || exit 1
trap 'rm -rf "$tmpdir"' EXIT

f1="$tmpdir/f1"
f2="$tmpdir/f2"
out="$tmpdir/out"

reference_numdiff=$(command -v numdiff)

errors=0

# check <expected exit status> <file1 content> <file2 content> [options]
check() {
    expected="$1"
    printf '%s\n' "$2" > "$f1"
    printf '%s\n' "$3" > "$f2"
    shift 3
    sh "$numdiff_cmd" "$@" "$f1" "$f2" > "$out" 2>&1
    status=$?
    if [ "$status" -ne "$expected" ]; then
        echo "FAIL: numdiff.sh $* returned $status, expected $expected"
        echo "  file1: $(cat "$f1")"
        echo "  file2: $(cat "$f2")"
        sed 's/^/  output: /' "$out"
        errors=$((errors + 1))
    else
        echo "ok: numdiff.sh $* -> $status"
    fi
    # cross-check with the numdiff program (only short options, which
    # both understand)
    if [ -n "$reference_numdiff" ] && [ "$expected" -ne 2 ]; then
        "$reference_numdiff" -q "$@" "$f1" "$f2" > /dev/null 2>&1
        ref_status=$?
        if [ "$ref_status" -ne "$status" ]; then
            echo "FAIL: numdiff $* returned $ref_status, numdiff.sh $status"
            errors=$((errors + 1))
        fi
    fi
}

# check_output <pattern> <file1 content> <file2 content> [options]:
# the output of numdiff.sh must match the extended regex <pattern>
check_output() {
    pattern="$1"
    printf '%s\n' "$2" > "$f1"
    printf '%s\n' "$3" > "$f2"
    shift 3
    sh "$numdiff_cmd" "$@" "$f1" "$f2" > "$out" 2>&1
    if grep -Eq -- "$pattern" "$out"; then
        echo "ok: output of numdiff.sh $* matches '$pattern'"
    else
        echo "FAIL: output of numdiff.sh $* doesn't match '$pattern':"
        sed 's/^/  output: /' "$out"
        errors=$((errors + 1))
    fi
}

echo "=== identical files and whitespace ==="
check 0 "Block MASS
   25   1.25000000E+02   # hh" "Block MASS
   25   1.25000000E+02   # hh"
check 0 "a 1 2" "a	 1    2   "
check 0 "" ""
check 1 "a b" "a c"
check 1 "1.0" "1.0 # comment"

printf '1 2\n3 4\n5 6\n' > "$f1"
sh "$numdiff_cmd" "$f1" "$f1" > "$out" 2>&1
status=$?
if [ "$status" -eq 0 ] && [ ! -s "$out" ]; then
    echo "ok: a file compared with itself -> 0"
else
    echo "FAIL: a file compared with itself returned $status, expected 0"
    sed 's/^/  output: /' "$out"
    errors=$((errors + 1))
fi

echo "=== numbers without tolerance ==="
check 0 "1.0" "1.0"
check 1 "1.0" "1.0000001"
check 1 "1" "-1"
check 1 "0" "1e-300"

echo "=== absolute tolerance ==="
check 0 "1.0" "1.05" -a 0.1
check 1 "1.0" "1.2" -a 0.1
check 0 "1.0" "1.05" --absolute-tolerance=0.1
check 1 "1.0" "1.2" --absolute-tolerance=0.1
check 0 "0" "-1e-20" -a 1e-15
check 0 "-1.5E+02" "-1.5000001E+02" -a 1e-4

echo "=== relative tolerance (|x - y|/min(|x|,|y|)) ==="
check 0 "1.25000000E+02" "1.25000001E+02" -r 1e-8
check 1 "1.25000000E+02" "1.25010000E+02" -r 1e-8
check 0 "100" "101" -r 0.0101
check 1 "100" "101" -r 0.0099
check 0 "1e-20" "1.000001e-20" --relative-tolerance=1e-5
check 1 "1e-20" "2e-20" --relative-tolerance=0.5
check 0 "1e-20" "2e-20" --relative-tolerance=1
check 1 "0" "1e-30" -r 1
check 1 "1" "-1" -r 1

echo "=== absolute or relative tolerance ==="
check 0 "1e-20" "2e-20" -r 1e-10 -a 1e-15
check 0 "1000" "1000.5" -r 1e-3 -a 1e-10
check 1 "1000" "1002" -r 1e-3 -a 1e-10

echo "=== number formats ==="
check 0 "1.5e3 .5 5. +2 -0.0" "1500 0.5 5 2 0" -a 0
check 0 "1.0E+00" "1.0e+00"
check 1 "1.0x" "1.0"
check 1 "nan" "1"

echo "=== different number of fields or lines ==="
check 1 "1 2 3" "1 2"
check 1 "1 2" "1 2 3"
check 1 "1
2" "1"
check 1 "1" "1
2"
check_output "different number of fields" "1 2 3" "1 2"
check_output "end of .*but .* continues" "1
2" "1"

echo "=== output ==="
check_output "line 2, field 3: 1\.5 <> 1\.6 \(abs\. diff\. 0\.1, rel\. diff\. 0\.0666667\)" "a b c
x y 1.5" "a b c
x y 1.6"
check_output "line 1, field 1: a <> b$" "a" "b"
check_output "rel\. diff\. inf" "0" "1"

printf '1 2 3\n' > "$f1"
printf '4 5 6\n' > "$f2"
n=$(sh "$numdiff_cmd" "$f1" "$f2" | wc -l)
if [ "$n" -eq 3 ]; then
    echo "ok: all 3 differences printed"
else
    echo "FAIL: $n differences printed, expected 3"
    errors=$((errors + 1))
fi
n=$(sh "$numdiff_cmd" -b "$f1" "$f2" | wc -l)
if [ "$n" -eq 1 ]; then
    echo "ok: -b prints 1 difference"
else
    echo "FAIL: -b printed $n differences, expected 1"
    errors=$((errors + 1))
fi
n=$(sh "$numdiff_cmd" -q "$f1" "$f2" | wc -c)
if [ "$n" -eq 0 ]; then
    echo "ok: -q prints nothing"
else
    echo "FAIL: -q printed $n characters"
    errors=$((errors + 1))
fi
check 1 "1 2 3" "4 5 6" --brief
check 1 "1 2 3" "4 5 6" --quiet
check 0 "1 2 3" "1 2 3" --silent

echo "=== errors ==="
check 2 "1" "1" -a
check 2 "1" "1" -a abc
check 2 "1" "1" -r 1e-3x
check 2 "1" "1" --unknown-option
check 2 "1" "1" -s
sh "$numdiff_cmd" "$f1" > /dev/null 2>&1
status=$?
if [ "$status" -eq 2 ]; then
    echo "ok: one file -> 2"
else
    echo "FAIL: one file returned $status, expected 2"
    errors=$((errors + 1))
fi
sh "$numdiff_cmd" "$f1" "$tmpdir/does-not-exist" > /dev/null 2>&1
status=$?
if [ "$status" -eq 2 ]; then
    echo "ok: missing file -> 2"
else
    echo "FAIL: missing file returned $status, expected 2"
    errors=$((errors + 1))
fi
sh "$numdiff_cmd" --help > /dev/null 2>&1
status=$?
if [ "$status" -eq 0 ]; then
    echo "ok: --help -> 0"
else
    echo "FAIL: --help returned $status, expected 0"
    errors=$((errors + 1))
fi

echo
if [ -n "$reference_numdiff" ]; then
    echo "Exit status cross-checked with $reference_numdiff"
else
    echo "numdiff program not found, no cross-check"
fi

if [ "$errors" -ne 0 ]; then
    echo "Test FAILED: $errors errors"
    exit 1
fi

echo "All tests passed."
exit 0
