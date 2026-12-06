#!/bin/bash
# Check changed Wolfram Language files with CodeInspector, reporting only findings
# on changed lines.
#
# Usage: wl-check.sh [-a] [-c <confidence>] [<base>] [-- <file>...]
#   <base>  commit to compare with (default: merge-base with origin/development)
#   -a      report findings on all lines, not only changed ones
#   -c      minimum confidence (default 0.9)
# Files default to the .m/.wl/.wlt files changed relative to <base> (including
# uncommitted and untracked ones). Untracked files are checked completely.
# Reports Fatal and Error findings with confidence >= threshold. Exit code 1 if any.
#
# Run it from a FlexibleSUSY checkout, e.g. before committing changes to meta/*.m
# or test/*.m.  Needs the Wolfram Engine or Mathematica (12.0 or later, with
# CodeInspector).  The kernel is started with $WL_CHECK_KERNEL (default: wolfram,
# else math).  It takes one kernel licence for a few seconds; the script refuses
# to run if $WL_CHECK_MAX_KERNELS (default 2, the limit of common licences) main
# kernels are already running.

set -u
all=0
conf=0.9
base=""
files=()
while [ $# -gt 0 ]; do
   case "$1" in
      -a) all=1 ;;
      -c) conf="$2"; shift ;;
      --) shift; files=("$@"); break ;;
      *) base="$1" ;;
   esac
   shift
done

root=$(git rev-parse --show-toplevel) || exit 2
cd "$root" || exit 2
[ -n "$base" ] || base=$(git merge-base origin/development HEAD 2>/dev/null) || base=HEAD

if [ ${#files[@]} -eq 0 ]; then
   mapfile -t files < <( { git diff --name-only "$base" -- '*.m' '*.wl' '*.wlt';
                           git ls-files --others --exclude-standard -- '*.m' '*.wl' '*.wlt'; } | sort -u)
fi
[ ${#files[@]} -gt 0 ] || { echo "wl-check: no Wolfram Language files changed relative to $base"; exit 0; }

kernel=${WL_CHECK_KERNEL:-}
if [ -z "$kernel" ]; then
   if command -v wolfram >/dev/null 2>&1; then kernel=wolfram; else kernel=math; fi
fi
command -v "$kernel" >/dev/null 2>&1 || { echo "wl-check: $kernel not found (set WL_CHECK_KERNEL)" >&2; exit 2; }

max_kernels=${WL_CHECK_MAX_KERNELS:-2}
if command -v pgrep >/dev/null 2>&1 &&
   [ "$(pgrep -x WolframKernel -a | grep -vc -- -subkernel)" -ge "$max_kernels" ]; then
   echo "wl-check: $max_kernels Wolfram kernels already running, not starting another (WL_CHECK_MAX_KERNELS)" >&2
   exit 2
fi

ranges=$(mktemp)
trap 'rm -f "$ranges"' EXIT
for f in "${files[@]}"; do
   [ -f "$f" ] || continue
   if [ $all -eq 1 ] || ! git ls-files --error-unmatch -- "$f" >/dev/null 2>&1; then
      printf '%s\t1\t1000000000\n' "$f" >> "$ranges"
   else
      git diff -U0 "$base" -- "$f" | sed -n 's/^@@ -[0-9,]* +\([0-9]*\)\(,\([0-9]*\)\)\? @@.*/\1 \3/p' |
         while read -r start count; do
            count=${count:-1}
            [ "$count" -eq 0 ] && continue
            printf '%s\t%d\t%d\n' "$f" "$start" $((start + count - 1)) >> "$ranges"
         done
   fi
done
[ -s "$ranges" ] || { echo "wl-check: nothing to check"; exit 0; }

RANGES="$ranges" CONF="$conf" "$kernel" -noprompt -run '
Needs["CodeInspector`"];
rows = StringSplit[#, "\t"]& /@ Select[ReadList[Environment["RANGES"], String], # =!= ""&];
byFile = GroupBy[rows, First -> ({ToExpression[#[[2]]], ToExpression[#[[3]]]}&)];
minConf = ToExpression[Environment["CONF"]];
n = 0;
KeyValueMap[Function[{f, rs},
   Module[{lints = CodeInspector`CodeInspect[File[f]]},
      Scan[Function[l,
         Module[{tag = l[[1]], desc = l[[2]], sev = l[[3]], data = l[[4]], line, col, endLine},
            {line, col} = data[CodeParser`Source][[1]];
            endLine = data[CodeParser`Source][[2, 1]];
            (* Fatal findings (syntax errors) are reported anywhere in the file:
               e.g. an unmatched bracket is reported at its opening line, which
               may be unchanged when the closing one was removed *)
            If[MemberQ[{"Fatal", "Error"}, sev] &&
               (sev === "Fatal" || TrueQ[data[ConfidenceLevel] >= minConf]) &&
               (sev === "Fatal" || AnyTrue[rs, #[[1]] <= endLine && line <= #[[2]]&]),
               n++;
               WriteString["stdout", f, ":", line, ":", col, ": ", sev, " ", tag,
                  " (", data[ConfidenceLevel], "): ",
                  StringReplace[ToString[desc], "``" -> "`"], "\n"]]]],
         lints]]], byFile];
WriteString["stdout", "wl-check: ", n, " finding(s) in ", Length[byFile], " file(s)\n"];
Exit[If[n > 0, 1, 0]]' 2>&1
