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

# Returns 0 if the argument is one finite number (scientific notation is
# allowed), 1 otherwise, e.g. for an empty string, "nan" or two numbers.
is_number() {
    printf '%s\n' "$1" | awk '
        NR > 1 || !/^[-+]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][-+]?[0-9]+)?$/ { bad = 1 }
        END { exit bad || NR != 1 }'
}

# Prints an entry of an SLHA block, nothing if it doesn't exist.  The
# file - is the standard input.
#
# Usage: slha_entry <file> <block> <entry>
#
# Example: slha_entry out.spc MASS 25
#          slha_entry out.spc Yu 3:3
slha_entry() {
    awk -v block="$2" -v entry="$3" '
        BEGIN { block = toupper(block); n = split(entry, key, ":") }
        toupper($1) == "BLOCK" { in_block = toupper($2) == block; next }
        toupper($1) == "DECAY" { in_block = 0; next }
        in_block {
            for (i = 1; i <= n; i++)
                if ($i != key[i]) next
            print $(n + 1)
        }' "$1"
}

# Returns 0 if two numbers agree within a relative tolerance (relative to
# the smaller one, as in utils/numdiff.sh).  Prints an error and returns 1
# if they don't, or if an argument is not a number.
#
# Usage: check_close <description> <num1> <num2> <relative tolerance>
check_close() {
    for _num in "$2" "$3" "$4"; do
        is_number "$_num" || {
            echo "Error: $1: not a number: '$_num'"
            return 1
        }
    done
    awk -v a="$2" -v b="$3" -v tol="$4" '
        function abs(x) { return x < 0 ? -x : x }
        BEGIN {
            min = abs(a) < abs(b) ? abs(a) : abs(b)
            exit !(abs(a - b) <= tol * min)
        }' || {
        echo "Error: $1: relative difference between $2 and $3 is larger than $4"
        return 1
    }
}

# Returns 0 if num1 < num2.  Prints an error and returns 1 if not, or if
# an argument is not a number.
#
# Usage: check_less <description> <num1> <num2>
check_less() {
    for _num in "$2" "$3"; do
        is_number "$_num" || {
            echo "Error: $1: not a number: '$_num'"
            return 1
        }
    done
    awk -v a="$2" -v b="$3" 'BEGIN { exit !(a + 0 < b + 0) }' || {
        echo "Error: $1: $2 is not less than $3"
        return 1
    }
}

# Checks the output of a spectrum generator: returns 1 if the file has no
# mass spectrum or if it contains an error (SPINFO entry 4).
#
# Usage: check_spectrum <SLHA output file>
check_spectrum() {
    if [ -n "$(slha_entry "$1" SPINFO 4)" ]; then
        echo "Error: problem reported in $1:"
        awk 'toupper($1) == "BLOCK" { p = toupper($2) == "SPINFO" } p && $1 == 4' "$1"
        return 1
    fi
    awk 'toupper($1) == "BLOCK" { p = toupper($2) == "MASS"; next }
         p && $1 ~ /^[0-9]+$/ { found = 1 }
         END { exit !found }' "$1" || {
        echo "Error: no mass spectrum in $1"
        return 1
    }
}

# Runs a FlexibleSUSY spectrum generator.  Returns 1 if it fails, if it
# reports a problem or if it writes no spectrum.  The input file - is the
# standard input.
#
# Usage: run_sg <executable> <SLHA input file> <SLHA output file>
run_sg() {
    # an output of an earlier run must not be mistaken for the new one
    rm -f "$3"
    "$1" --slha-input-file="$2" --slha-output-file="$3" || {
        echo "Error: $1 failed (exit status $?)"
        return 1
    }
    check_spectrum "$3"
}

# Runs SOFTSUSY's softpoint.x.  Returns 1 if it fails, if it reports a
# problem or if it writes no spectrum.
#
# Usage: run_softsusy <executable> <SLHA input file> <SLHA output file>
run_softsusy() {
    rm -f "$3"
    "$1" leshouches < "$2" > "$3" || {
        echo "Error: $1 failed (exit status $?)"
        return 1
    }
    check_spectrum "$3"
}

# Compares two files with utils/numdiff.sh and prints the test result.
# Returns 1 if they differ, if they can't be compared or if one of them
# has no data (lines other than comments and block headers).
#
# Usage: check_files_close <abs. tolerance> <rel. tolerance> <file1> <file2>
check_files_close() {
    for _file in "$3" "$4"; do
        grep -Eiqv '^[[:space:]]*(#|block[[:space:]]|$)' "$_file" || {
            echo "Error: no data to compare in $_file"
            echo "Test result: FAIL"
            return 1
        }
    done
    "$(dirname "$0")/../utils/numdiff.sh" \
        --absolute-tolerance="$1" --relative-tolerance="$2" "$3" "$4" || {
        echo ""
        echo "Error: $3 and $4 differ by more than $2, or can't be compared"
        echo "Test result: FAIL"
        return 1
    }
    echo ""
    echo "Test result: OK"
}
