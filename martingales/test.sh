#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B check_constant.py
python3 -B check_rate.py
python3 -B check_response.py
python3 -B check_linear.py
python3 -B check_crossover.py
python3 -B check_critical.py
result=$(mktemp)
trap 'rm -f "$result"' EXIT
python3 -B check_passage.py > "$result"
diff -u checks.txt "$result"
cat "$result"
