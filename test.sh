#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B verify_kernel.py
lean Kernel.lean
sh joint/test.sh
