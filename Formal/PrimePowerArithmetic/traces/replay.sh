#!/usr/bin/env bash
set -euo pipefail
exports=$(realpath "$1")
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
g++ -O3 -std=c++20 trace.cpp -o "$work/trace"
while read -r digest name; do
  path="$exports/$name.zst"
  observed=$(zstd -dc < "$path" | sha256sum)
  test "${observed%% *}" = "$digest"
  base="${name##*/}"
  zstd -dc < "$path" | "$work/trace" > "$work/${base%.solution.ndjson}.edges"
done < selected.sha256
python3 -B check.py "$work"
cp retrace.py paths.sha256 "$work/"
(cd "$work" && python3 retrace.py && sha256sum -c paths.sha256)
cmp paths.csv "$work/paths.csv"
