#!/bin/sh

# Without COLLIER or LoopTools (loop library 0 = softsusy) the decays with
# tree-level contributions are calculated as with COLLIER, and only the
# loop-induced ones (h -> g g, gamma gamma, Z gamma) are skipped, with a
# warning in DCINFO.

BASEDIR=$(dirname $0)
FSCONFIG="$BASEDIR/../flexiblesusy-config"
SM_EXE="${BASEDIR}/../models/SM/run_SM.x"
SLHA_IN="${BASEDIR}/../models/SM/LesHouches.in.SM"
OUT_SOFTSUSY="${BASEDIR}/test_SM_decays_without_loop_library.softsusy.spc"
OUT_COLLIER="${BASEDIR}/test_SM_decays_without_loop_library.collier.spc"
print_block="$BASEDIR/../utils/print_slha_block.awk"

[ "$("$FSCONFIG" --with-SM)" = yes ] && [ -x "${SM_EXE}" ] || {
    echo "Error: SM needs to be build!"
    exit 1;
}

run_point() {
    { cat "${SLHA_IN}";
      cat <<EOF
Block FlexibleSUSY
   31   $1   # loop library
Block FlexibleDecay
    0   1    # calculate decays
    1   0    # print all channels
EOF
    } | "${SM_EXE}" --slha-input-file=- --slha-output-file="$2"
}

run_point 0 "${OUT_SOFTSUSY}" || { echo "Error: run with loop library 0 failed"; exit 1; }
run_point 1 "${OUT_COLLIER}"  || { echo "Error: run with loop library 1 failed"; exit 1; }

# partial width of h -> final state ($2 $3), or "none"
partial_width() {
    awk -v a="$2" -v b="$3" '
        /^DECAY/ { in_h = ($2 == 25); width = $3; next }
        /^[Bb][Ll][Oo][Cc][Kk]/ { in_h = 0 }
        in_h && $2 == 2 && (($3 == a && $4 == b) || ($3 == b && $4 == a)) { print $1 * width; found = 1 }
        END { if (!found) print "none" }' "$1"
}

errors=0

for fs in "22 22" "21 21" "22 23"; do
    set -- $fs
    [ "$(partial_width "${OUT_SOFTSUSY}" $1 $2)" = none ] || {
        echo "Error: loop-induced h -> $1 $2 calculated without COLLIER or LoopTools"
        errors=$((errors + 1))
    }
    [ "$(partial_width "${OUT_COLLIER}" $1 $2)" != none ] || {
        echo "Error: h -> $1 $2 missing with COLLIER"
        errors=$((errors + 1))
    }
done

# the decays with tree-level contributions agree (the loop library only
# changes the spectrum slightly)
for fs in "-5 5" "-15 15" "-4 4" "-24 24" "23 23"; do
    set -- $fs
    w0=$(partial_width "${OUT_SOFTSUSY}" $1 $2)
    w1=$(partial_width "${OUT_COLLIER}" $1 $2)
    awk -v x="$w0" -v y="$w1" 'BEGIN { exit !(x != "none" && y != "none" && y > 0 && (x - y)^2 < (1e-6 * y)^2) }' || {
        echo "Error: h -> $1 $2: width $w0 without COLLIER, $w1 with COLLIER"
        errors=$((errors + 1))
    }
done

awk -f "$print_block" -v block=DCINFO "${OUT_SOFTSUSY}" | grep -q 'loop-induced decays not calculated' || {
    echo "Error: no warning about the loop-induced decays in DCINFO"
    errors=$((errors + 1))
}

[ $errors = 0 ] || { echo "Test FAILED: $errors error(s)"; exit 1; }

echo "Test passed."
