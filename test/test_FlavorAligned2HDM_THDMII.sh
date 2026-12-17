#!/bin/sh

# Checks FlavorAligned2HDM against THDMII: with xi_e = xi_d = xi_u = 0,
# eta = 0 and lambda_6 = lambda_7 = 0 the flavour-aligned 2HDM is the
# type II 2HDM, with the same potential, so the Higgs masses must
# agree.  They agree only to about 0.2%, as the models determine the
# Yukawa couplings differently (FlavorAligned2HDM from the SM ones,
# THDMII with its threshold corrections).
#
# FlavorAligned2HDM used to ignore M122IN: Re(M122), fixed by the input,
# and Im(M122), fixed by the EWSB, didn't count as fixing M122, which
# was then overwritten by an automatic input M122Input = 0 after the
# EWSB (M_H+- 189 instead of 214 GeV at this point).

BASEDIR=$(dirname $0)

# shellcheck source=test.sh
. "$BASEDIR/test.sh"

fa_exe="$BASEDIR/../models/FlavorAligned2HDM/run_FlavorAligned2HDM.x"
thdm_exe="$BASEDIR/../models/THDMII/run_THDMII.x"
fa_slha="$BASEDIR/../model_files/FlavorAligned2HDM/LesHouches.in.FlavorAligned2HDM"
thdm_slha="$BASEDIR/../model_files/THDMII/LesHouches.in.THDMII"
numdiff="$BASEDIR/../utils/numdiff.sh"
print_block="$BASEDIR/../utils/print_slha_block.awk"
tmp="$BASEDIR/test_FlavorAligned2HDM_THDMII.tmp"

for exe in "$fa_exe" "$thdm_exe"; do
    if test ! -x "$exe"; then
        echo "Error: spectrum generator not found: $exe"
        exit 1
    fi
done

failed=0

set_slha_entries "$fa_slha" FlexibleDecay 0 0 MINPAR 6 0 MINPAR 7 0 MINPAR 11 0 \
                 MINPAR 12 0 MINPAR 13 0 MINPAR 14 0 > "$tmp.fa.in.spc"
set_slha_entries "$thdm_slha" FlexibleDecay 0 0 MINPAR 6 0 MINPAR 7 0 > "$tmp.thdm.in.spc"

# the points must agree in all other inputs
for m in fa thdm; do
    for block in MINPAR EXTPAR SMINPUTS; do
        awk -f "$print_block" -v block=$block -v omit_comments=1 "$tmp.$m.in.spc" |
            awk '$1 < 11 || "'$block'" != "MINPAR"'
    done > "$tmp.$m.inputs"
done
if ! sh "$numdiff" "$tmp.fa.inputs" "$tmp.thdm.inputs"; then
    echo "Error: the inputs of the two models differ"
    failed=1
fi

"$fa_exe" --slha-input-file="$tmp.fa.in.spc" --slha-output-file="$tmp.fa.out.spc" > /dev/null 2>&1 ||
    { echo "Error: FlavorAligned2HDM failed"; failed=1; }
"$thdm_exe" --slha-input-file="$tmp.thdm.in.spc" --slha-output-file="$tmp.thdm.out.spc" > /dev/null 2>&1 ||
    { echo "Error: THDMII failed"; failed=1; }

# Higgs masses by PDG code: h, H, A, H+-
for m in fa thdm; do
    awk -f "$print_block" -v block=MASS -v omit_comments=1 "$tmp.$m.out.spc" |
        awk '$1 == 25 || $1 == 35 || $1 == 36 || $1 == 37 { print $1, $2 }' | LC_ALL=C sort > "$tmp.$m.higgs"
    echo "$m: $(tr '\n' ' ' < "$tmp.$m.higgs")"
done
if test "$(wc -l < "$tmp.fa.higgs")" -ne 4 || ! sh "$numdiff" -r 5e-3 "$tmp.fa.higgs" "$tmp.thdm.higgs"; then
    echo "Error: the Higgs masses differ by more than 0.5%"
    failed=1
fi

if test $failed -ne 0; then
    echo "Test status: FAIL"
    exit 1
fi

for m in fa thdm; do
    rm -f "$tmp.$m.in.spc" "$tmp.$m.out.spc" "$tmp.$m.inputs" "$tmp.$m.higgs"
done

echo "Test status: OK"
