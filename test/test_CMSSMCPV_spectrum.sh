#!/bin/sh

# spectrums are the same.

BASEDIR=$(dirname $0)
# shellcheck source=test.sh
. "$BASEDIR/test.sh"

cmssmcpv_input="$BASEDIR/test_CMSSMCPV_wrong_higgs_state.in.spc"
cmssmcpv_output="$BASEDIR/test_CMSSMCPV_wrong_higgs_state.out.spc"
cmssm_output="$BASEDIR/test_CMSSM_wrong_higgs_state.out.spc"
rel_error="0.0001"

cmssm_exe="$BASEDIR/../models/CMSSM/run_CMSSM.x"
cmssmcpv_exe="$BASEDIR/../models/CMSSMCPV/run_CMSSMCPV.x"

if test ! -x "$cmssmcpv_exe"; then
    echo "Error: CMSSMCPV spectrum generator not found: $cmssmcpv_exe"
    exit 1
fi

if test ! -x "$cmssm_exe"; then
    echo "Error: CMSSM spectrum generator not found: $cmssm_exe"
    exit 1
fi

echo -n "running CMSSMCPV point ... "
run_sg "$cmssmcpv_exe" "$cmssmcpv_input" "$cmssmcpv_output" || exit 1
echo "done"
echo "CMSSMCPV SLHA input file:  $cmssmcpv_input"
echo "CMSSMCPV SLHA output file: $cmssmcpv_output"

echo -n "running CMSSMCPV point ... "
run_sg "$cmssm_exe" "$cmssmcpv_input" "$cmssm_output" || exit 1
echo "done"
echo "CMSSM SLHA input file:  $cmssmcpv_input"
echo "CMSSM SLHA output file: $cmssm_output"

mh_cmssmcpv=$(slha_entry "$cmssmcpv_output" MASS 25)
mh_cmssm=$(slha_entry "$cmssm_output" MASS 25)

if check_close "Mh in the CMSSM and the CMSSMCPV" "$mh_cmssm" "$mh_cmssmcpv" "$rel_error"; then
    echo "Test status: OK"
else
    echo "Test status: FAIL"
    exit 1
fi

exit 0
