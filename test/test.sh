# This file contains helper functions for test scripts

# compares two floating point numbers for equality
# with a given maximum relative deviation
#
# Note: scientific notation is allowed
CHECK_EQUAL_FRACTION() {
    if test $# -lt 3 ; then
        echo "Error: CHECK_EQUAL_FRACTION: Too few arguments"
        echo "Usage: CHECK_EQUAL_FRACTION $num1 $num2 $fraction"
        exit 1
    fi

    [ -z "$1" -o "x$1" = "x-" ] && {
        echo "Error: CHECK_EQUAL_FRACTION: first argument is not a number: $1"
        exit 1
    }

    [ -z "$2" -o "x$2" = "x-" ] && {
        echo "Error: CHECK_EQUAL_FRACTION: second argument is not a number: $2"
        exit 1
    }

    [ -z "$3" -o "x$3" = "x-" ] && {
        echo "Error: CHECK_EQUAL_FRACTION: third argument is not a number: $3"
        exit 1
    }

    # awk instead of bc, because bc calculates with a fixed number of
    # decimals, i.e. without any significant digit for small numbers
    awk -v num1="$1" -v num2="$2" -v frac="$3" '
        function abs(x) { return x < 0 ? -x : x }
        function is_number(x) {
            return x ~ /^[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$/
        }
        BEGIN {
            if (!is_number(num1) || !is_number(num2) || !is_number(frac)) exit 1
            num1 += 0; num2 += 0; frac += 0
            amax = abs(num1) > abs(num2) ? abs(num1) : abs(num2)
            exit !(abs(num1 - num2) <= frac * amax)
        }' || {
        echo "Test failed: $1 =r= $2 with fraction $3"
        return 1
    }
}

# returns minimum of two numbers
min() {
    local a=$(echo "$1" | sed -e 's/[eE]+*/*10^/')
    local b=$(echo "$2" | sed -e 's/[eE]+*/*10^/')
    cat <<EOF | bc -l
define min(i,j) {
    if (i < j) return i
    return j
}

min($a,$b)
EOF
}

# returns maximum of two numbers
max() {
    local a=$(echo "$1" | sed -e 's/[eE]+*/*10^/')
    local b=$(echo "$2" | sed -e 's/[eE]+*/*10^/')
    cat <<EOF | bc -l
define max(i,j) {
    if (i > j) return i
    return j
}

max($a,$b)
EOF
}

# Prints an SLHA input file with entries changed or added.
#
# Usage: set_slha_entries <file> <block> <entry> <value> [<block> <entry> <value> ...]
#
# A missing entry is added at the end of its block; the block must exist.
set_slha_entries() {
    local file="$1"
    shift
    awk -v settings="$*" '
        BEGIN {
            n = split(settings, s, " ")
            for (i = 1; i + 2 <= n; i += 3) {
                key = toupper(s[i]) SUBSEP s[i + 1]
                value[key] = s[i + 2]
                blocks[toupper(s[i])] = 1
            }
        }
        function flush(   k, parts) {
            for (k in value) {
                split(k, parts, SUBSEP)
                if (parts[1] == block && !(k in done)) {
                    print "   " parts[2] "   " value[k]
                    done[k] = 1
                }
            }
        }
        /^[Bb][Ll][Oo][Cc][Kk]/ { flush(); block = toupper($2); print; next }
        {
            k = block SUBSEP $1
            if ((k in value) && !(k in done)) {
                print "   " $1 "   " value[k]
                done[k] = 1
                next
            }
            print
        }
        END { flush() }' "$file"
}
