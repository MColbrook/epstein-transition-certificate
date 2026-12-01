#!/usr/bin/env bash
# Regenerate the data and verify the subdivision of the shape domain.
set -euo pipefail
export LC_ALL=C
unset PYTHONOPTIMIZE
if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "Usage: bash replay.sh NEW_OUTPUT_DIRECTORY [both|forward|reverse]" >&2
    exit 2
fi
order=${2:-both}
case "$order" in both|forward|reverse) ;; *) echo "Unknown order: $order" >&2; exit 2 ;; esac
src=$(cd -- "$(dirname -- "$0")" && pwd)
mkdir -- "$1"
out=$(cd -- "$1" && pwd)
python=${PYTHON:-python3}
compiler=${CXX:-g++}
"$python" -c 'import sys, flint, numpy; assert __debug__; print("Python", sys.version.split()[0], "python-flint", flint.__version__, "NumPy", numpy.__version__)'
"$python" "$src/frames.py" "$out/frames.txt"
"$python" "$src/reference.py" > "$out/reference.txt" 2> "$out/reference.log"
"$python" "$src/local.py" > "$out/local.log"
"$python" "$src/kernels.py" "$out/kernels.bin"
(cd -- "$out" && sha256sum -c "$src/results/kernels.sha256")
"$compiler" -std=c++17 -O3 -fno-fast-math -ffp-contract=off -Wall -Wextra -pedantic "$src/cover.cpp" -o "$out/cover"
if [[ "$order" != reverse ]]; then
    "$out/cover" "$out/kernels.bin" "$out/reference.txt" "$out/frames.txt" > "$out/forward.log"
    cat "$out/forward.log"
fi
if [[ "$order" != forward ]]; then
    "$out/cover" "$out/kernels.bin" "$out/reference.txt" "$out/frames.txt" reverse > "$out/reverse.log"
    cat "$out/reverse.log"
fi
for file in reference.txt frames.txt local.log reference.log; do
    diff -u --strip-trailing-cr "$src/results/$file" "$out/$file"
done
for file in forward.log reverse.log; do
    if [[ -f "$out/$file" ]]; then
        diff -u --strip-trailing-cr "$src/results/$file" "$out/$file"
    fi
done
