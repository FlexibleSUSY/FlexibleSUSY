#!/bin/sh

# Checks that the Fortran symbols of model_specific/MSSM_higgs have
# FlexibleSUSY's own names (suffix FS).  Himalaya contains the same
# routines under their original names.  If FlexibleSUSY used these names
# too, Himalaya would call FlexibleSUSY's copy and share its common block
# without a common lock, which makes the Higgs masses irreproducible.

BASEDIR=$(dirname "$0")
libdir="$BASEDIR/../model_specific/MSSM_higgs"

if ! command -v nm > /dev/null 2>&1; then
    echo "nm not found, skipping the test"
    exit 0
fi

error=0

for obj in mssm_twoloophiggs_impl.o dilogc.o; do
    # defined global symbols, without the leading underscore of macOS
    symbols=$(nm -g "$libdir/$obj" |
                  awk 'NF == 3 && $2 != "U" { sub(/^_/, "", $3); print $3 }')

    if [ -z "$symbols" ]; then
        echo "FAIL: no symbols found in $obj"
        error=1
        continue
    fi

    for symbol in $symbols; do
        case "$symbol" in
            *fs_|dilogc_) ;;
            *) echo "FAIL: $obj defines $symbol, which has no suffix FS"
               error=1 ;;
        esac
    done
done

if [ "$error" -eq 0 ]; then
    echo "Test result: OK"
else
    echo "Test result: FAIL"
fi

exit "$error"
