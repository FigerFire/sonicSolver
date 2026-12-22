#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir "$1"
export TMPDIR="$PWD/$1"
for name in joint surface; do
 src=joint.cpp
 if [ "$name" = surface ]; then src=../ghost1216/surface.cpp; fi
 dir="$1/$name"
 mkdir -p "$dir/result"
 clang++ -std=c++17 -O2 -I../../src "$src" ../../build/lib/ibm/libSF_ibm.a -o "$dir/check" >"$dir/build.log" 2>&1
 (cd "$dir"; ./check >result/metrics.txt 2>run.log)
done
shasum -a 256 "$1"/*/check ../../build/lib/ibm/libSF_ibm.a >"$1/sha.txt"
