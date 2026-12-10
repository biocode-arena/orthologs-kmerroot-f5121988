#!/bin/sh
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec g++ -O3 -std=c++17 -pthread "$base/orthogroups.cpp" -o "$base/orthogroups"
