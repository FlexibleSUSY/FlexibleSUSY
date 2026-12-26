#!/bin/sh

# Checks that flexiblesusy-config accepts every option listed in its
# help, and that the C preprocessor flags contain the flags of the
# enabled loop libraries.

BASEDIR=$(dirname "$0")
FSCONFIG="${BASEDIR}/../flexiblesusy-config"

[ -x "$FSCONFIG" ] || { echo "Error: $FSCONFIG is not executable"; exit 1; }

errors=0

# options of the form --with-<...> are placeholders
options=$("$FSCONFIG" --help | sed -n 's/^  \(--[-a-z0-9]*\)\([ ,].*\)\{0,1\}$/\1/p' | grep -v -e '^--with-$' -e '^--help$')

[ -n "$options" ] || { echo "Error: no options found in the help"; exit 1; }

for option in $options; do
    "$FSCONFIG" "$option" > /dev/null 2>&1 || {
        echo "Error: option $option is listed in the help but unknown"
        errors=$((errors + 1))
    }
done

cppflags=$("$FSCONFIG" --cppflags)

for flag in $("$FSCONFIG" --loopfuncflags); do
    case " $cppflags " in
        *" $flag "*) ;;
        *)
            echo "Error: --cppflags doesn't contain $flag from --loopfuncflags"
            errors=$((errors + 1)) ;;
    esac
done

if [ $errors -eq 0 ]; then
    echo "Test status: OK"
else
    echo "Test status: FAIL"
fi

exit $errors
