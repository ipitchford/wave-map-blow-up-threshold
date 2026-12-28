#!/bin/sh
set -eu
case "$0" in */*) CDPATH='' cd -P -- "${0%/*}" ;; esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
export RAYON_NUM_THREADS=1
case "$#" in 1|2) ;; *) echo 'usage: ./replay.sh quick|full [-O]' >&2; exit 2 ;; esac
case "$1" in quick|full) ;; *) echo 'expected quick or full' >&2; exit 2 ;; esac
if [ "$#" = 2 ]; then
    if [ "$2" != "-O" ]; then echo 'expected -O' >&2; exit 2; fi
    exec python3 -B -P -u -O replay.py "$1"
fi
exec python3 -B -P -u replay.py "$1"
