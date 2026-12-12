#!/bin/sh
set -eu
case $0 in */*) cd "${0%/*}" ;; esac

# Reduce startup overhead for small FASTA files when GCC's runtime
# archives are available. The OpenMP and C libraries stay dynamic.
set --
if [ -f "$(g++ -print-file-name=libstdc++.a)" ]; then
    set -- -static-libstdc++ -static-libgcc -Wl,--gc-sections
fi
exec g++ -std=c++17 -O3 -march=native -fopenmp -fno-math-errno -s "$@" main.cpp -o rivulet
