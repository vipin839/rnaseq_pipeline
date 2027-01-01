#!/bin/sh
# Acceptance test of one installed copy: a small complete analysis, from reads to the report, with the installed
# program and nothing else. Only new folders below the given work folder are used.
#   packaging/acceptance.sh COMMAND WORK_FOLDER [PACKAGE.whl]
# COMMAND: the installed rnaseq-pipeline (full path). PACKAGE: its files must be exactly the installed ones.
# Needs python3 only to make the synthetic reads and to answer the questions of the program.
set -eu
[ $# -eq 2 ] || [ $# -eq 3 ] || { sed -n '2,7p' "$0"; exit 2; }
cmd=$1 work=$2 here=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
[ -x "$cmd" ] || { echo "not an installed program: $cmd" >&2; exit 2; }
[ ! -e "$work" ] || { echo "exists already: $work" >&2; exit 2; }
mkdir -p "$work"
exec python3 "$here/packaging/acceptance.py" "$cmd" "$work" ${3+"$3"}
