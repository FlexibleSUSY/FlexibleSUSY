#!/bin/sh

BASEDIR=$(dirname $0)
# shellcheck source=test.sh
. "$BASEDIR/test.sh"

mssm_exe="$BASEDIR/../models/CMSSM/run_CMSSM.x"
softsusy_exe="$BASEDIR/../test/SOFTSUSY/run_softpoint.x"

input="$BASEDIR/test_CMSSM_gluino.spc.in"
output="$BASEDIR/test_CMSSM_gluino.spc.out"
softsusy_output="$BASEDIR/test_CMSSM_gluino.softsusy.spc.out"

# The gluino masses differ by 2.2e-4, like the running M3 at the SUSY
# scale (2.4e-4).  This is the size of higher-order effects: 1-loop
# instead of 2-loop threshold corrections shift the mass by 2.1e-3.  The
# loop correction to the mass is 7 %, so a wrong sign of M3 in it would
# still be found.
rel_error="0.0005"

if test ! -x "$mssm_exe"; then
    echo "Error: CMSSM spectrum generator not found: $mssm_exe"
    exit 1
fi

if test ! -x "$softsusy_exe"; then
    echo "Error: SoftsusyNMSSM spectrum generator not found: $softsusy_exe"
    exit 1
fi

echo -n "running CMSSM point ... "
run_sg "$mssm_exe" "$input" "$output" || exit 1
echo "done"
echo "CMSSM SLHA input file:  $input"
echo "CMSSM SLHA output file: $output"

echo -n "running CMSSM point ... "
run_softsusy "$softsusy_exe" "$input" "$softsusy_output" || exit 1
echo "done"
echo "SoftsusyNMSSM SLHA input file:  $input"
echo "SoftsusyNMSSM SLHA output file: $softsusy_output"

# the sign of the mass is a convention
mg_mssm=$(slha_entry "$output" MASS 1000021 | sed 's/^-//')
mg_softsusy=$(slha_entry "$softsusy_output" MASS 1000021 | sed 's/^-//')

echo "FlexibleSUSY gluino pole mass: $mg_mssm"
echo "SoftSUSY     gluino pole mass: $mg_softsusy"

if check_close "gluino pole mass in SOFTSUSY and FlexibleSUSY" "$mg_softsusy" "$mg_mssm" "$rel_error"; then
    echo "Test status: OK"
else
    echo "Test status: FAIL"
    exit 1
fi

exit 0
