#!/bin/sh

# Compares two text files field by field, allowing numerical
# differences within given tolerances.  A portable replacement for the
# numdiff program (https://www.nongnu.org/numdiff/), which is not
# packaged by all distributions.
#
# Fields are separated by whitespace (the amount of whitespace does not
# matter).  Two fields are equal if they are equal as strings, or if
# both are numbers whose absolute difference is <= the absolute
# tolerance or whose relative difference |x - y|/min(|x|,|y|) is <= the
# relative tolerance (as in numdiff).  The default tolerances are 0.
#
# Exit status: 0 if the files are equal, 1 if they differ, 2 on error.
#
# Usage: numdiff.sh [options] <file1> <file2>

abs_tol=0
rel_tol=0
brief=0
quiet=0

usage() {
    cat <<EOF
Usage: $(basename "$0") [options] <file1> <file2>

Compares two files field by field, allowing numerical differences.
Prints the fields that differ.

Options:
  -a, --absolute-tolerance=<x>  maximum absolute difference (default: 0)
  -r, --relative-tolerance=<x>  maximum relative difference (default: 0)
  -b, --brief                   print only the first difference
  -q, --quiet                   print nothing, only set the exit status
  -h, --help                    print this help and exit

Two numbers are considered equal if their absolute difference or their
relative difference |x - y|/min(|x|,|y|) is within the tolerance.

Exit status: 0 if the files are equal, 1 if they differ, 2 on error.
EOF
}

is_number() {
    printf '%s\n' "$1" | grep -Eq '^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?$'
}

while [ $# -gt 0 ]; do
    case "$1" in
        -a|-r)
            if [ $# -lt 2 ]; then
                echo "Error: option $1 needs an argument" >&2
                exit 2
            fi
            case "$1" in
                -a) abs_tol="$2" ;;
                -r) rel_tol="$2" ;;
            esac
            shift ;;
        --absolute-tolerance=*) abs_tol="${1#*=}" ;;
        --relative-tolerance=*) rel_tol="${1#*=}" ;;
        -b|--brief) brief=1 ;;
        -q|--quiet|--silent) quiet=1 ;;
        -h|--help) usage; exit 0 ;;
        --) shift; break ;;
        -?*)
            echo "Error: unknown option: $1" >&2
            usage >&2
            exit 2 ;;
        *) break ;;
    esac
    shift
done

if [ $# -ne 2 ]; then
    echo "Error: two files are required" >&2
    usage >&2
    exit 2
fi

for t in "$abs_tol" "$rel_tol"; do
    if ! is_number "$t"; then
        echo "Error: tolerance is not a number: $t" >&2
        exit 2
    fi
done

for f in "$1" "$2"; do
    if [ ! -r "$f" ]; then
        echo "Error: cannot read file: $f" >&2
        exit 2
    fi
done

awk -v file1="$1" -v file2="$2" \
    -v abs_tol="$abs_tol" -v rel_tol="$rel_tol" \
    -v brief="$brief" -v quiet="$quiet" '
function abs(x) { return x < 0 ? -x : x }

function is_number(s) {
    return s ~ /^[+-]?([0-9]+\.?[0-9]*|\.[0-9]+)([eE][+-]?[0-9]+)?$/
}

# returns 1 if the fields a and b are equal within the tolerances
function fields_equal(a, b,    x, y, d, m) {
    if (a == b "") return 1
    if (!is_number(a) || !is_number(b)) return 0
    x = a + 0; y = b + 0
    d = abs(x - y)
    if (d <= abs_tol + 0) return 1
    m = abs(x) < abs(y) ? abs(x) : abs(y)
    if (m > 0 && d <= (rel_tol + 0) * m) return 1
    return 0
}

function report(msg) {
    ndiff++
    if (!quiet) print msg
    if (brief) exit 1
}

BEGIN {
    ndiff = 0
    line = 0
    while (1) {
        r1 = (getline l1 < file1)
        if (file1 == file2) {
            # both names refer to the same input stream in awk
            r2 = r1; l2 = l1
        } else {
            r2 = (getline l2 < file2)
        }
        if (r1 < 0 || r2 < 0) {
            print "Error: cannot read " (r1 < 0 ? file1 : file2) > "/dev/stderr"
            exit 2
        }
        if (r1 == 0 && r2 == 0) break
        line++
        if (r1 == 0) { report("line " line ": end of " file1 ", but " file2 " continues: " l2); break }
        if (r2 == 0) { report("line " line ": end of " file2 ", but " file1 " continues: " l1); break }
        n1 = split(l1, f1)
        n2 = split(l2, f2)
        n = n1 > n2 ? n1 : n2
        for (i = 1; i <= n; i++) {
            if (i > n1 || i > n2) {
                report("line " line ": different number of fields (" n1 " vs. " n2 ")\n  < " l1 "\n  > " l2)
                break
            }
            if (!fields_equal(f1[i], f2[i])) {
                msg = "line " line ", field " i ": " f1[i] " <> " f2[i]
                if (is_number(f1[i]) && is_number(f2[i])) {
                    x = f1[i] + 0; y = f2[i] + 0
                    m = abs(x) < abs(y) ? abs(x) : abs(y)
                    msg = msg sprintf(" (abs. diff. %g, rel. diff. %s)", abs(x - y),
                                      m > 0 ? sprintf("%g", abs(x - y)/m) : "inf")
                }
                report(msg)
            }
        }
    }
    exit (ndiff > 0 ? 1 : 0)
}'
