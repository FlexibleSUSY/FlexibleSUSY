#!/bin/sh

# run_decays_SM.x calculates the decays for the input parameters in a
# spectrum file: they must agree with those of run_SM.x, and errors in the
# input or in the spectrum must be reported.

BASEDIR=$(dirname "$0")
FSCONFIG="$BASEDIR/../flexiblesusy-config"
SM_EXE="${BASEDIR}/../models/SM/run_SM.x"
DECAYS_EXE="${BASEDIR}/../models/SM/run_decays_SM.x"
SLHA_IN="${BASEDIR}/../models/SM/LesHouches.in.SM"
OUT="${BASEDIR}/test_SM_run_decays"
print_block="$BASEDIR/../utils/print_slha_block.awk"

[ "$("$FSCONFIG" --with-SM)" = yes ] && [ -x "${SM_EXE}" ] && [ -x "${DECAYS_EXE}" ] || {
    echo "Error: SM needs to be build!"
    exit 1;
}

errors=0

error() {
    echo "Error: $*"
    errors=$((errors + 1))
}

# writes the input with the loop library $1 and the additional lines $2 to $3
write_input() {
    { cat "${SLHA_IN}";
      cat <<EOF
Block FlexibleSUSY
   31   $1   # loop library
Block FlexibleDecay
    0   1    # calculate decays
    1   0    # print all channels
$2
EOF
    } > "$3"
}

decay_blocks() {
    awk '/^[Bb][Ll][Oo][Cc][Kk]/ { p = 0 } /^DECAY/ { p = 1 } p' "$1"
}

### same decays as run_SM.x ############################################

# the second point changes alpha_em(0), used in h -> gamma gamma
for extra in "" "Block FlexibleSUSYInput
    0   0.0080   # alpha_em(0)"; do
    write_input 1 "$extra" "$OUT.in.spc"
    "${SM_EXE}" --slha-input-file="$OUT.in.spc" --slha-output-file="$OUT.ref.spc" ||
        error "run_SM.x failed"

    # from the input file and from the spectrum
    for in in "$OUT.in.spc" "$OUT.ref.spc"; do
        "${DECAYS_EXE}" "$in" "$OUT.out.spc" || error "run_decays_SM.x failed for $in"
        decay_blocks "$OUT.ref.spc" > "$OUT.ref.decays.spc"
        decay_blocks "$OUT.out.spc" > "$OUT.out.decays.spc"
        [ -s "$OUT.ref.decays.spc" ] || error "no decays from run_SM.x"
        cmp "$OUT.ref.decays.spc" "$OUT.out.decays.spc" || error "decays differ for $in"
    done
done

### loop library without loop-induced decays: replaced #################

write_input 0 "" "$OUT.in.spc"
"${DECAYS_EXE}" "$OUT.in.spc" "$OUT.out.spc" || error "run_decays_SM.x failed with loop library 0"
decay_blocks "$OUT.out.spc" | grep -q ' 22 *22 ' ||
    error "h -> gamma gamma missing with loop library 0"

### problems of the spectrum ###########################################

rm -f "$OUT.out.spc"
write_input 1 "Block MINPAR
    1   -0.2   # LambdaIN" "$OUT.in.spc"
"${DECAYS_EXE}" "$OUT.in.spc" "$OUT.out.spc" 2> /dev/null &&
    error "exit status 0 for a point with problems"
awk -f "$print_block" -v block=SPINFO "$OUT.out.spc" | grep -q '^ *4 ' ||
    error "no problem in SPINFO"
[ -z "$(decay_blocks "$OUT.out.spc")" ] || error "decays of an invalid spectrum"

### errors in the input ################################################

"${DECAYS_EXE}" "$OUT.does_not_exist" "$OUT.out.spc" 2> /dev/null
[ $? = 1 ] || error "exit status isn't 1 for a missing input file"

write_input 1 "    2   141  # higher-order corrections" "$OUT.in.spc"
"${DECAYS_EXE}" "$OUT.in.spc" "$OUT.out.spc" 2> /dev/null
[ $? = 1 ] || error "exit status isn't 1 for FlexibleDecay[2] = 141"

[ $errors = 0 ] || { echo "Test FAILED: $errors error(s)"; exit 1; }

echo "Test passed."
