#!/bin/sh
set -eu
cd "$(dirname "$0")"
lean --version
lean Joint.lean
python3 -B verify.py
python3 -B sampler.py 1 1/5
python3 -B sampler.py 1 1
