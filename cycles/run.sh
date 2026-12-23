#!/bin/sh
set -eu
cd "$(dirname "$0")"
dest=$(mktemp -d)
trap 'rm -f "$dest"/*.txt; rmdir "$dest"' EXIT
for t in disks blocks bracket stream transform constants matrix optimal collision local; do
    echo "$t"
    python3 -EBS "tests/$t.py" >"$dest/$t.txt"
    diff -u "logs/$t.txt" "$dest/$t.txt"
done
echo "All checks agree"
