#!/bin/sh

BASEDIR=$(dirname $0)
# shellcheck source=test.sh
. "$BASEDIR/test.sh"
UTILSDIR=${BASEDIR}/../utils
print_block="$UTILSDIR/print_slha_block.awk"

slha_in="$BASEDIR/test_CMSSMCKM_spectrum.spc.in"
FS_out="$BASEDIR/test_CMSSMCKM_spectrum.spc.out.FS"
SS_out="$BASEDIR/test_CMSSMCKM_spectrum.spc.out.SS"

sed_cmd=`command -v sed`
awk_cmd=`command -v awk`
FS="$BASEDIR/../models/CMSSMCKM/run_CMSSMCKM.x"
SS="$BASEDIR/../test/SOFTSUSY/run_softpoint.x"
rel_error="3e-3"

if [ -z "$sed_cmd" ]; then
    echo "Error: sed command not found"
    exit 1
fi

if [ -z "$awk_cmd" ]; then
    echo "Error: awk command not found"
    exit 1
fi

if test ! -x "$FS"; then
    echo "Error: CMSSMCKM spectrum generator not found: $FS"
    exit 1
fi

if test ! -x "$SS"; then
    echo "Error: SOFTSUSY spectrum generator not found: $SS"
    exit 1
fi

remove_unused_blocks() {
    $awk_cmd -f "$print_block" -v block=VCKM
}

echo "running FS ..."
run_sg "$FS" "$slha_in" "$FS_out" || exit 1
echo "done"

echo "running SS ..."
run_softsusy "$SS" "$slha_in" "$SS_out" || exit 1
echo "done"

$sed_cmd -i -e 's/#.*//' $FS_out
$sed_cmd -i -e 's/#.*//' $SS_out

cp $FS_out $FS_out~
cp $SS_out $SS_out~

remove_unused_blocks < $FS_out~ > $FS_out
remove_unused_blocks < $SS_out~ > $SS_out

exit_code=0

check_files_close 1.0e-12 "$rel_error" \
                  "$FS_out" "$SS_out" || exit_code=1

exit $exit_code
