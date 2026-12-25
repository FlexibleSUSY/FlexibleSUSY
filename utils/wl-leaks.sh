#!/bin/bash
# Report variables that functions in changed Wolfram Language files assign without
# localizing them (utils/wl-leaks.wl), only on changed lines.
#
# Usage: wl-leaks.sh [-a] [<base>] [-- <file>...]
#   <base>  commit to compare with (default: merge-base with origin/development)
#   -a      report findings on all lines, not only changed ones
# Files default to the .m/.wl files changed relative to <base> (including
# uncommitted and untracked ones). Untracked files are checked completely.
# Exit code 1 if anything is reported.  Package state ("[state]") and
# variables localized by Block in a caller are reported too: check each finding.
#
# Run it from a FlexibleSUSY checkout, e.g. before committing changes to meta/*.m.
# Needs the Wolfram Engine or Mathematica (12.2 or later, with CodeParser).  The
# kernel is started with $WL_CHECK_KERNEL (default: wolfram, else math).  It takes
# one kernel licence for a few seconds; the script refuses to run if
# $WL_CHECK_MAX_KERNELS (default 2) main kernels are already running.

set -u
all=0
base=""
files=()
while [ $# -gt 0 ]; do
   case "$1" in
      -a) all=1 ;;
      --) shift; files=("$@"); break ;;
      *) base="$1" ;;
   esac
   shift
done

root=$(git rev-parse --show-toplevel) || exit 2
cd "$root" || exit 2
[ -n "$base" ] || base=$(git merge-base origin/development HEAD 2>/dev/null) || base=HEAD

if [ ${#files[@]} -eq 0 ]; then
   # no mapfile: macOS has bash 3.2
   while IFS= read -r f; do files+=("$f"); done < <(
      { git diff --name-only "$base" -- '*.m' '*.wl';
        git ls-files --others --exclude-standard -- '*.m' '*.wl'; } | sort -u)
fi
existing=()
# ${a[@]+"${a[@]}"}: with set -u, bash < 4.4 fails on an empty array
for f in ${files[@]+"${files[@]}"}; do [ -f "$f" ] && existing+=("$f"); done
[ ${#existing[@]} -gt 0 ] || { echo "wl-leaks: no Wolfram Language files changed relative to $base"; exit 0; }

kernel=${WL_CHECK_KERNEL:-}
if [ -z "$kernel" ]; then
   if command -v wolfram >/dev/null 2>&1; then kernel=wolfram; else kernel=math; fi
fi
command -v "$kernel" >/dev/null 2>&1 || { echo "wl-leaks: $kernel not found (set WL_CHECK_KERNEL)" >&2; exit 2; }

max_kernels=${WL_CHECK_MAX_KERNELS:-2}
if command -v pgrep >/dev/null 2>&1 &&
   [ "$(pgrep -x WolframKernel -a | grep -vc -- -subkernel)" -ge "$max_kernels" ]; then
   echo "wl-leaks: $max_kernels Wolfram kernels already running, not starting another (WL_CHECK_MAX_KERNELS)" >&2
   exit 2
fi

ranges=$(mktemp)
trap 'rm -f "$ranges"' EXIT
for f in "${existing[@]}"; do
   if [ $all -eq 1 ] || ! git ls-files --error-unmatch -- "$f" >/dev/null 2>&1; then
      printf '%s\t1\t1000000000\n' "$f" >> "$ranges"
   else
      git diff -U0 "$base" -- "$f" | sed -n -E 's/^@@ -[0-9,]* \+([0-9]+)(,([0-9]+))? @@.*/\1 \3/p' |
         while read -r start count; do
            count=${count:-1}
            [ "$count" -eq 0 ] && continue
            printf '%s\t%d\t%d\n' "$f" "$start" $((start + count - 1)) >> "$ranges"
         done
   fi
done
[ -s "$ranges" ] || { echo "wl-leaks: nothing to check"; exit 0; }

findings=$(WL_LEAKS_FILES="${existing[*]}" "$kernel" -noprompt -run 'Get["utils/wl-leaks.wl"]; Exit[]' 2>&1) ||
   { echo "$findings"; echo "wl-leaks: kernel failed" >&2; exit 2; }

# keep the findings on changed lines; other kernel output (e.g. errors) is kept
echo "$findings" | awk -F'\t' -v ranges="$ranges" '
   BEGIN { while ((getline l < ranges) > 0) { split(l, r, "\t"); n++; rf[n] = r[1]; rs[n] = r[2]; re[n] = r[3] } }
   {
      if (match($0, /^[^:]+:[0-9]+: /)) {
         split(substr($0, 1, RLENGTH), p, ":")
         for (i = 1; i <= n; i++)
            if (rf[i] == p[1] && rs[i] <= p[2] + 0 && p[2] + 0 <= re[i]) { print; c++; break }
      } else if ($0 != "") { print; c++ }
   }
   END { printf "wl-leaks: %d finding(s)\n", c; exit (c > 0) }'
