#!/bin/sh

# Tests the SLHA helper scripts utils/print_slha_block.awk,
# utils/slha_sort_blocks.sh and utils/scan-slha.sh with small inputs and
# a fake spectrum generator, which returns its input.

BASEDIR=$(dirname "$0")
UTILS="$BASEDIR/../utils"
tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/test_slha_scripts.XXXXXX") || exit 1
trap 'rm -rf "$tmpdir"' EXIT

errors=0

# check <description> <expected> <result>
check() {
    if [ "$2" != "$3" ]; then
        echo "FAIL: $1"
        echo "expected:"; echo "$2"
        echo "obtained:"; echo "$3"
        errors=$((errors + 1))
    fi
}

cat > "$tmpdir/in.slha" <<EOF
Block MINPAR
    3   10
Block Yu Q= 100
  1  1   1e-05
  3  3   0.9
Block Yu Q= 200
  3  3   0.8
Block MASS   # block of masses
   25   125
DECAY 25 4e-03
   0.6  2  5  -5
Block AU
  3  3   -100
EOF

### print_slha_block.awk

check "decay table after the printed block" "\
Block MASS   # block of masses
   25   125" "$(awk -f "$UTILS/print_slha_block.awk" -v block=MASS "$tmpdir/in.slha")"

check "all blocks with the same name" "\
Block Yu Q= 100
  1  1   1e-05
  3  3   0.9
Block Yu Q= 200
  3  3   0.8" "$(awk -f "$UTILS/print_slha_block.awk" -v block=yu "$tmpdir/in.slha")"

### slha_sort_blocks.sh

check "sorted blocks" "\
Block AU
  3  3   -100
Block MASS   # block of masses
   25   125
Block MINPAR
    3   10
Block Yu Q= 100
  1  1   1e-05
  3  3   0.9
Block Yu Q= 200
  3  3   0.8
DECAY 25 4e-03
   0.6  2  5  -5" "$(LC_ALL=C sh "$UTILS/slha_sort_blocks.sh" "$tmpdir/in.slha")"

### scan-slha.sh

cat > "$tmpdir/sg.sh" <<'EOF'
#!/bin/sh
cat
EOF
chmod +x "$tmpdir/sg.sh"

# scan <range> <output> [<option>]: prints the data lines
scan() {
    sh "$UTILS/scan-slha.sh" --spectrum-generator="$tmpdir/sg.sh" \
       --slha-input-file="$tmpdir/in.slha" --scan-range="$1" --output="$2" $3 2>&1 |
        grep -v '^#' | awk '{ for (i = 1; i <= NF; i++) $i = $i + 0; print }'
}

check "scan over a parameter with one index" "\
1 0.8
20.5 0.8
40 0.8" "$(scan 'MINPAR[3]=1~40:2' 'MINPAR[3],Yu[3:3]')"

check "scan over a matrix element" "\
1 10
1.5 10
2 10" "$(scan 'Yu[3:3]=1~2:2' 'Yu[3:3],MINPAR[3]')"

check "scan in scientific notation from a negative number" "\
-1000
0
1000" "$(scan 'AU[3:3]=-1e3~1E+3:2' 'AU[3:3]')"

check "logarithmic scan" "\
1
10
100" "$(scan 'MINPAR[3]=1~100:2' 'MINPAR[3]' --step-size=log | awk '{ printf "%.10g\n", $1 }')"

check "scan with 0 steps" "2" "$(scan 'MINPAR[3]=2~40:0' 'MINPAR[3]')"

for range in 'MINPAR[3]=1' 'MINPAR=1~2:3' 'MINPAR[3]=1~2:x'; do
    sh "$UTILS/scan-slha.sh" --spectrum-generator="$tmpdir/sg.sh" \
       --slha-input-file="$tmpdir/in.slha" --scan-range="$range" \
       --output='MINPAR[3]' > /dev/null 2>&1 && {
        echo "FAIL: invalid scan range $range accepted"
        errors=$((errors + 1))
    }
done

if [ $errors -eq 0 ]; then
    echo "Test status: OK"
else
    echo "Test status: FAIL"
fi

exit $errors
