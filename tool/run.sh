#!/bin/sh
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ "$#" -ne 3 ]; then
  echo "usage: $0 <proteomes.tar> <out.tsv> <threads>" >&2
  exit 2
fi
exec "$base/orthogroups" "$1" "$2" "$3"
