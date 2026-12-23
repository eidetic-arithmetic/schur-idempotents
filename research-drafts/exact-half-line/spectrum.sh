#!/usr/bin/env bash
# Check the connection from the two-spacing interval to the older bands.
# See spectrum.tex, Section 2, for the analytical dependencies.
set -euo pipefail
cd "$(dirname "$0")"
build=$(mktemp -d)
trap 'rm -f "$build"/{doublet,pave,wide,fine}; rmdir "$build"' EXIT
gpp=${CXX:-g++}
flags=(-std=c++17 -O3 -ffp-contract=off -fno-fast-math)
python3 spectrum.py
python3 fine_grid.py
"$gpp" "${flags[@]}" doublet.cpp -o "$build/doublet"
"$build/doublet"
"$gpp" "${flags[@]}" -DSCHUR_FINE paving.cpp -o "$build/fine"
"$gpp" "${flags[@]}" -DSCHUR_WIDE paving.cpp -o "$build/wide"
"$gpp" "${flags[@]}" paving.cpp -o "$build/pave"
xz -dc fine.dat.xz | "$build/fine"
xz -dc scales-b.dat.xz | "$build/wide"
xz -dc scales-a.dat.xz | "$build/pave"
xz -dc paving.dat.xz paving-{15..59..2}.dat.xz | "$build/pave"
