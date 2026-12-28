#!/bin/sh

# This script sorts the blocks of the given SLHA input.  Blocks with the
# same name (e.g. at different scales) are printed together, and the
# decay tables are printed after the blocks.
#
# Examples:
#
#   slha_sort_blocks.sh input.slha
#
#   cat input.slha | slha_sort_blocks.sh

[ $# -ge 1 ] && [ -f "$1" ] && input="$1" || input="-"

input=$(cat ${input})

blocks=$(echo "${input}" | awk 'tolower($1) == "block" && !seen[tolower($2)]++ { print $2 }' | sort)

for block in ${blocks} ; do
    echo "${input}" | awk -f "$(dirname "$0")/print_slha_block.awk" -v block="${block}" -v omit_comments=1
done

echo "${input}" | awk '
    tolower($1) == "decay" { is_decay = 1 }
    tolower($1) == "block" { is_decay = 0 }
    is_decay && !/^[ \t]*#/'
