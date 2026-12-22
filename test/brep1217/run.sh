#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir "$1"
cd "$1"
mkdir tmp
export TMPDIR="$PWD/tmp"
clang++ -std=c++17 -O2 -I../../../src ../check.cpp ../../../build/lib/methods/libSF_geometry.a -o check >build.log 2>&1
shasum -a 256 check ../../../build/lib/methods/libSF_geometry.a >sha256.txt
status=0
for name in box thin cylinder cap sparse seam tfi powers; do
 mkdir -p "$name/result"
 (cd "$name"; ../check "$name" >result/metrics.txt 2>run.log) || status=1
 echo "$name"; cat "$name/result/metrics.txt" "$name/run.log"
done
exit "$status"
