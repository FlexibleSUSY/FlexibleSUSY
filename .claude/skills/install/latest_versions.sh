#!/usr/bin/env bash
# Prints the newest released version of each FlexibleSUSY dependency,
# with the minimum version FlexibleSUSY needs and where to download it.
# It only reads web pages (GitHub and GitLab APIs, download pages) and
# needs curl or wget.
#
# Usage: bash latest_versions.sh
#
# hepforge.org (SARAH, COLLIER) answers scripts with a bot-check page;
# for those the script prints the page to open in a browser instead.

set -u

have() { command -v "$1" > /dev/null 2>&1; }

# use curl, or wget if curl is missing or can't connect (e.g. curl
# error 77, CA certificates not readable, in some fresh images)
probe_url=https://api.github.com
curl_error=""
if have curl && curl_error=$(curl -sS --max-time 20 -o /dev/null "$probe_url" 2>&1); then
    fetch() { curl -sSL --max-time 30 "$@" 2> /dev/null; }
elif have wget && wget -q --timeout=20 -O /dev/null "$probe_url"; then
    fetch() { wget -q --timeout=30 -O - "$@" 2> /dev/null; }
else
    echo "Error: can't reach $probe_url with curl or wget." >&2
    [ -n "$curl_error" ] && echo "   $curl_error" >&2
    have curl || echo "   curl isn't installed." >&2
    have wget || echo "   wget isn't installed." >&2
    echo "   Check the network, a proxy (https_proxy) or the CA certificates." >&2
    exit 1
fi

# newest of the version numbers read from stdin (one per line)
newest() { grep -E '^[0-9]+(\.[0-9]+)+$' | sort -t. -k1,1n -k2,2n -k3,3n -k4,4n | tail -n 1; }

# newest release tag of a GitHub repository; $2: sed expression that
# turns a tag into a version number (default: strip a leading v)
github() {
    fetch "https://api.github.com/repos/$1/tags?per_page=100" |
        grep -o '"name": *"[^"]*"' | sed -e 's/"name": *"//' -e 's/"$//' |
        sed -e "${2:-s/^v//}" | newest
}

# newest release tag of a GitLab project ($1 URL-encoded)
gitlab() {
    fetch "https://gitlab.com/api/v4/projects/$1/repository/tags?per_page=100" |
        grep -o '"name":"[^"]*"' | sed -e 's/"name":"//' -e 's/"$//' -e 's/^v//' | newest
}

# newest <prefix><version>.tar.gz linked from a web page
page() {
    fetch "$1" | grep -o -E "$2[0-9]+(\.[0-9]+)+\.tar\.gz" |
        sed -e "s/^$2//" -e 's/\.tar\.gz$//' | newest
}

printf '%-13s %-9s %-9s %s\n' "Package" "newest" "minimum" "download"
# $4: download URL, left out when the version is unknown
row() { printf '%-13s %-9s %-9s %s\n' "$1" "${2:-?}" "$3" "$([ -n "$2" ] && echo "$4")"; }

v=$(github boostorg/boost 's/^boost-//')
row Boost "$v" "1.62 (not 1.64)" "https://archives.boost.io/release/$v/source/boost_${v//./_}.tar.gz"
v=$(gitlab libeigen%2Feigen)
row Eigen "$v" 3.3 "https://gitlab.com/libeigen/eigen/-/archive/$v/eigen-$v.tar.gz"
v=$(page https://ftp.gnu.org/gnu/gsl/ gsl-)
row GSL "$v" 2.0 "https://ftp.gnu.org/gnu/gsl/gsl-$v.tar.gz"
v=$(page https://www.feynarts.de/looptools/ LoopTools-)
row LoopTools "$v" "-" "https://www.feynarts.de/looptools/LoopTools-$v.tar.gz"
v=$(page https://www.feynarts.de/ FeynArts-)
row FeynArts "$v" 3.10 "https://www.feynarts.de/FeynArts-$v.tar.gz (or FeynInstall)"
v=$(page https://www.feynarts.de/formcalc/ FormCalc-)
row FormCalc "$v" 9.8 "https://www.feynarts.de/formcalc/FormCalc-$v.tar.gz (or FeynInstall)"
v=$(page https://www.niu.edu/spmartin/TSIL/ tsil-)
row TSIL "$v" "-" "https://www.niu.edu/spmartin/TSIL/tsil-$v.tar.gz"
v=$(github Himalaya-Library/Himalaya)
row Himalaya "$v" 2.0.0 "https://github.com/Himalaya-Library/Himalaya/archive/refs/tags/$v.tar.gz"
v=$(github GM2Calc/GM2Calc)
row GM2Calc "$v" 2.1.0 "https://github.com/GM2Calc/GM2Calc/archive/refs/tags/v$v.tar.gz"
v=$(gitlab higgsbounds%2Fhiggstools)
row HiggsTools "$v" 1.1.4 "https://gitlab.com/higgsbounds/higgstools/-/archive/v$v/higgstools-v$v.tar.gz"
v=$(gitlab higgsbounds%2Fhbdataset)
row HBDataSet "$v" "-" "https://gitlab.com/higgsbounds/hbdataset/-/archive/v$v/hbdataset-v$v.tar.gz"
v=$(gitlab higgsbounds%2Fhsdataset)
row HSDataSet "$v" "-" "https://gitlab.com/higgsbounds/hsdataset/-/archive/v$v/hsdataset-v$v.tar.gz"
row Lilith "master" "-" "git clone https://github.com/sabinekraml/Lilith-2"
# hepforge: the version is only known if the page isn't the bot check
for p in SARAH:sarah:SARAH- COLLIER:collier:collier-; do
    IFS=: read -r name host prefix <<< "$p"
    v=$(page "https://$host.hepforge.org/downloads/" "$prefix")
    if [ -n "$v" ]; then
        row "$name" "$v" "$([ "$name" = SARAH ] && echo 4.11.0 || echo -)" "https://$host.hepforge.org/downloads/$prefix$v.tar.gz"
    else
        row "$name" "?" "$([ "$name" = SARAH ] && echo 4.11.0 || echo -)" "open https://$host.hepforge.org/downloads/ in a browser (bot check)"
    fi
done
echo
echo "A '?' means the lookup failed (network, rate limit of the GitHub API: 60 requests per hour)."
