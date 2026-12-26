#!/bin/sh
set -eu
cd "$(dirname "$0")"
for f in verify independent controls
do
    python3 -B "$f.py"
done
