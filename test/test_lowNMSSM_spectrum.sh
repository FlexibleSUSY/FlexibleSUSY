#!/bin/sh

# spectrums are the same.

BASEDIR=$(dirname $0)
# shellcheck source=test.sh
. "$BASEDIR/test.sh"

lowmssm_input="$BASEDIR/test_lowNMSSM_pseudoscalar.in.spc"
lowmssm_output="$BASEDIR/test_lowNMSSM_spectrum_lowNMSSM.out.spc"
softsusy_output="$BASEDIR/test_lowNMSSM_spectrum_SoftsusyNMSSM.out.spc"
# the lightest Higgs masses differ by 3.9e-5
rel_error="0.0001"

softsusy_exe="$BASEDIR/../test/SOFTSUSY/run_softpoint.x"
lowmssm_exe="$BASEDIR/../models/lowNMSSM/run_lowNMSSM.x"

if test ! -x "$lowmssm_exe"; then
    echo "Error: lowNMSSM spectrum generator not found: $lowmssm_exe"
    exit 1
fi

if test ! -x "$softsusy_exe"; then
    echo "Error: SoftsusyNMSSM spectrum generator not found: $softsusy_exe"
    exit 1
fi

echo -n "running lowNMSSM point ... "
run_sg "$lowmssm_exe" "$lowmssm_input" "$lowmssm_output" || exit 1
echo "done"
echo "lowNMSSM SLHA input file:  $lowmssm_input"
echo "lowNMSSM SLHA output file: $lowmssm_output"

echo -n "running lowNMSSM point ... "
run_softsusy "$softsusy_exe" "$lowmssm_input" "$softsusy_output" || exit 1
echo "done"
echo "SoftsusyNMSSM SLHA input file:  $lowmssm_input"
echo "SoftsusyNMSSM SLHA output file: $softsusy_output"

mh_lownmssm=$(slha_entry "$lowmssm_output" MASS 25)
mh_softsusy=$(slha_entry "$softsusy_output" MASS 25)

if check_close "Mh in SOFTSUSY and lowNMSSM" "$mh_softsusy" "$mh_lownmssm" "$rel_error"; then
    echo "Test status: OK"
else
    echo "Test status: FAIL"
    exit 1
fi

exit 0
