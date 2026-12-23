#!/bin/sh
set -eu
cd "$(dirname "$0")"
export SOURCE_DATE_EPOCH=1798052400
for pass in 1 2 3; do
  pdflatex -no-shell-escape -halt-on-error -interaction=batchmode paper.tex
done
