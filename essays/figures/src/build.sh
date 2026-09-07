#!/bin/bash
# Rebuild the figures: ./build.sh [name ...]. Needs latex, tikz, pgfplots and dvisvgm.
cd "$(dirname "$0")" || exit 1
tmp=$(mktemp -d); trap 'rm -r "$tmp"' EXIT
[ $# -gt 0 ] || set -- $(ls *.tex | grep -v '^style' | sed 's/\.tex$//')
one() {
  latex -interaction=nonstopmode -halt-on-error -output-directory="$tmp" "$1.tex" >"$tmp/$1.out" 2>&1 ||
    { echo "FAILED $1"; grep -A4 '^!' "$tmp/$1.out"; return 1; }
  dvisvgm --no-fonts --bbox=papersize --precision=2 --scale=1.12 -o "../$1.svg" "$tmp/$1.dvi" >"$tmp/$1.log" 2>&1 || cat "$tmp/$1.log"
}
export -f one; export tmp
printf '%s\n' "$@" | xargs -P 6 -I{} bash -c 'one {}'
