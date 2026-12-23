#!/bin/bash
# Offline replay from the extracted packet root. Uses an isolated scratch DIRECTORY,
# not a security boundary. Inspect the source before executing it.
set -euo pipefail
base=$(cd "$(dirname "$0")" && pwd)
cd "$base"
mode=$(printf '%s' "$*" | cut -d' ' -f1)
export OMP_NUM_THREADS=$(printenv OMP_NUM_THREADS || echo 4)
export PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cpp(){ g++ -std=c++17 -fopenmp -O3 "$1.cpp" -o "$work/$1"; }
checkpy(){
    local file=$1
    shift
    python3 -B "$file.py" "$@" > "$work/$file.txt"
    diff -u "$file.txt" "$work/$file.txt"
    echo "$file passed"
}
case "$mode" in
small)
    checkpy rings 8
    checkpy relations
    checkpy paths 6
    checkpy block_variance 12
    cpp verify_blocks
    for k in 2 4 8 10 11 12;do "$work/verify_blocks" "$k"; done > "$work/verify_blocks.txt"
    diff -u verify_blocks.txt "$work/verify_blocks.txt"
    echo 'block enumeration passed'
    ;;
analytic)
    checkpy analytic_checks
    ;;
certificate|reconstruct)
    cpp check_density
    if [ "$mode" = reconstruct ];then cpp density;fi
    cd "$work"
    for d in 7 11 14; do
        if [ "$mode" = reconstruct ]; then
            case "$d" in
              7) ./density 7 360 360 ;;
              11) ./density 11 600 900 ;;
              14) ./density 14 850 1450 ;;
            esac
            for side in lo hi; do
                name="depth$d-$side.bin"
                expected=$(awk -v f="tables/$name" '$2==f {print $1}' "$base/TABLES.sha256")
                printf "%s  %s\n" "$expected" "$name" | sha256sum -c -
            done
        else
            for side in lo hi;do ln -s "$base/tables/depth$d-$side.bin" .;done
        fi
        ./check_density "$d" | tee -a results.txt
    done
    diff -u "$base/density-results.txt" results.txt
    echo 'density tables passed'
    ;;
pdf)
    for f in arches weighted loops density;do
       for pass in 1 2; do
         pdflatex -no-shell-escape -interaction=batchmode -halt-on-error -output-directory="$work" "$f.tex"
       done
       if grep -E 'Overfull|undefined references|^!' "$work/$f.log";then exit 1;fi
       pdfinfo "$work/$f.pdf" | grep 'Pages:'
    done
    ;;
*) echo 'Usage: bash reproduce.sh small|analytic|certificate|reconstruct|pdf' >&2;exit 1;;
esac
