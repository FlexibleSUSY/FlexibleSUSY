#!/bin/sh

# Tests the helper functions of test/test.sh: they must fail for missing
# values, empty files and failing spectrum generators.

BASEDIR=$(dirname "$0")
# shellcheck source=test.sh
. "$BASEDIR/test.sh"

tmp=$(mktemp -d) || exit 1
trap 'rm -rf "$tmp"' EXIT
errors=0

# expect <status> <command> [arguments]
expect() {
    expected="$1"
    shift
    "$@" > "$tmp/log" 2>&1
    status=$?
    if [ "$status" -eq "$expected" ]; then
        echo "ok: $* -> $status"
    else
        echo "FAIL: $* returned $status, expected $expected"
        cat "$tmp/log"
        errors=1
    fi
}

# expect_entry <expected value> <file> <block> <entry>
expect_entry() {
    value=$(slha_entry "$2" "$3" "$4")
    if [ "$value" = "$1" ]; then
        echo "ok: slha_entry $2 $3 $4 -> '$value'"
    else
        echo "FAIL: slha_entry $2 $3 $4 printed '$value', expected '$1'"
        errors=1
    fi
}

two_lines="1
2"

for x in 1 -1 +1.5 .5 1. 1e5 -1.25E-03 1.0e+00; do expect 0 is_number "$x"; done
for x in "" - . e5 nan inf 1x "1 2" "$two_lines"; do expect 1 is_number "$x"; done

expect 0 check_close x 1.0 1.0000001 1e-6
expect 1 check_close x 1.0 1.00001 1e-6
expect 0 check_close x 0 0 0
expect 1 check_close x 1 -1 0.1
expect 1 check_close x 2.37376e-20 2.37476e-20 1e-5
expect 1 check_close x "" 1 1
expect 1 check_close x 1 "" 1
expect 1 check_close x 1 1 ""
expect 1 check_close x "" "" 1

expect 0 check_less x 9 10
expect 0 check_less x -1e-12 1e-13
expect 1 check_less x 1 1
expect 1 check_less x "" 1
expect 1 check_less x 1 ""

cat > "$tmp/good" <<EOF2
Block SPINFO
     1   FlexibleSUSY
Block MASS   # masses
    25   1.25E+02   # hh
Block Yu Q= 9.1E+01
  3  3   9.0E-01   # Yu(3,3)
DECAY  25  1.0E-03
    25   7
EOF2
{ cat "$tmp/good"; printf 'Block SPINFO\n     4   no convergence\n'; } > "$tmp/problem"
printf 'Block MASS\n# comment\n\n' > "$tmp/nodata"
: > "$tmp/empty"

expect_entry 1.25E+02 "$tmp/good" mass 25
expect_entry 9.0E-01 "$tmp/good" Yu 3:3
expect_entry "" "$tmp/good" MASS 24
expect_entry "" "$tmp/good" HMIX 1

expect 0 check_spectrum "$tmp/good"
for f in problem nodata empty missing; do expect 1 check_spectrum "$tmp/$f"; done

cp "$tmp/good" "$tmp/copy"
expect 0 check_files_close 0 0 "$tmp/good" "$tmp/copy"
expect 1 check_files_close 0 0 "$tmp/good" "$tmp/problem"
for f in nodata empty missing; do
    expect 1 check_files_close 0 0 "$tmp/$f" "$tmp/$f"
done

# spectrum generators that copy a file to the output
make_sg() {
    cat > "$tmp/sg" <<EOF2
#!/bin/sh
for arg; do
    case "\$arg" in
        --slha-output-file=*) cat "$1" > "\${arg#*=}" ;;
        leshouches) cat "$1" ;;
    esac
done
exit $2
EOF2
    chmod +x "$tmp/sg"
}

for run in run_sg run_softsusy; do
    make_sg "$tmp/good" 0
    expect 0 $run "$tmp/sg" "$tmp/good" "$tmp/out"
    make_sg "$tmp/good" 1
    expect 1 $run "$tmp/sg" "$tmp/good" "$tmp/out"
    make_sg "$tmp/problem" 0
    expect 1 $run "$tmp/sg" "$tmp/good" "$tmp/out"
    make_sg "$tmp/empty" 0
    expect 1 $run "$tmp/sg" "$tmp/good" "$tmp/out"
done

# an old output file must not hide that no new one was written
cp "$tmp/good" "$tmp/out"
printf '#!/bin/sh\nexit 0\n' > "$tmp/sg"
expect 1 run_sg "$tmp/sg" "$tmp/good" "$tmp/out"

if [ $errors -eq 0 ]; then
    echo "Test result: OK"
else
    echo "Test result: FAIL"
fi

exit $errors
