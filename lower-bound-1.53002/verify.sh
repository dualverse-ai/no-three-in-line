#!/bin/sh
set -eu

case "$#:${1-}" in
    1:--help|1:-h)
        cat <<'HELP'
Usage: ./verify.sh [--hash-only | --help]

With no options, verify the SHA-256 manifest and run:
  1. The primary exact interval certificate (supplement/verify_pillar1_quad.py)
  2. The 536-pivot quadrature cross-check (supplement/crosscheck_quad.py)
  3. The independent exact interval replay (independent_replay/quad_kernel_replay.c)

Requirements for hash-only and full runs: GNU-compatible sha256sum.
Full runs also require mktemp, Python 3.10+, and a C11 compiler (cc) with
OpenMP, __int128, and the undefined-behavior sanitizer (UBSan).

Options:
  --hash-only  Verify SHA256SUMS.txt without compiling or running C code.
  --help       Show this help message.
HELP
        exit 0
        ;;
    0:|1:--hash-only) ;;
    *)
        printf '%s\n' 'Usage: ./verify.sh [--hash-only | --help]' >&2
        exit 2
        ;;
esac

case ${TMPDIR:-/tmp} in
    /*) ;;
    *) TMPDIR="$(pwd -P)/$TMPDIR" ;;
esac
CDPATH= cd -P -- "$(dirname -- "$0")"
sha256sum --strict --check SHA256SUMS.txt
if [ "${1-}" = "--hash-only" ]; then
    exit 0
fi

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
export OMP_THREAD_LIMIT="${OMP_THREAD_LIMIT:-4}"

run_dir=$(mktemp -d "${TMPDIR:-/tmp}/ntl135-verify.XXXXXXXX")
trap 'rm -rf -- "$run_dir"' EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM
export TMPDIR="$run_dir"

printf '\n=== 1. Primary exact continuum certificate ===\n'
(cd supplement && python3 -I -S verify_pillar1_quad.py)

printf '\n=== 2. Numerical quadrature cross-check (536 pivots) ===\n'
# Keep supplement/ on sys.path so crosscheck_quad.py imports verify_pillar1_quad.
(cd supplement && python3 -E -B crosscheck_quad.py)

printf '\n=== 3. Independent exact interval replay (UBSan enabled) ===\n'
cc -O3 -std=c11 -Wall -Wextra -Werror -fopenmp \
   -fsanitize=undefined -fno-sanitize-recover=all \
   independent_replay/quad_kernel_replay.c -o "$run_dir/quad_kernel_replay"
"$run_dir/quad_kernel_replay" supplement/rho_pillar1_quad.json
