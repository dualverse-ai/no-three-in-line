#!/usr/bin/env bash
set -euo pipefail

package_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cd "$package_dir"

usage() {
    printf 'Usage: %s [--hash-only | --quick | --full [threads (1-32)]]\n' "$0" >&2
    exit 2
}

mode=${1---quick}
case "$mode" in
    --hash-only|--quick)
        [[ $# -le 1 ]] || usage
        ;;
    --full)
        [[ $# -le 2 ]] || usage
        threads=${2-4}
        [[ $threads =~ ^([1-9]|[12][0-9]|3[012])$ ]] || usage
        ;;
    *) usage ;;
esac

sha256sum -c SHA256SUMS.txt
if [[ $mode == --hash-only ]]; then
    exit 0
fi

build_dir=$(mktemp -d "${TMPDIR:-/tmp}/ntl146-verify.XXXXXXXX")
trap 'rm -rf -- "$build_dir"' EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM

compiler=${CXX:-g++}
common_flags=(-O3 -std=c++17 -pthread -Wall -Wextra)
ubsan_flags=(-fsanitize=signed-integer-overflow -fsanitize-trap=signed-integer-overflow)
source_file="$package_dir/m83_verify_int128.cpp"
data_file="$package_dir/m85_p17_cert_final_96.dat"

check_lines() {
    local binary=$1 log=$2
    "$binary" "$data_file" --lines-only | tee "$log"
    grep -Fxq 'mass 1445334499/921600000' "$log" || { printf 'FAIL exact mass\n' >&2; exit 1; }
    grep -Fxq 'line_ub 19192320/9600000' "$log" || { printf 'FAIL exact line bound\n' >&2; exit 1; }
    printf 'PASS exact mass and line bound (< 2)\n'
}

if [[ $mode == --quick ]]; then
    printf 'Compiling unmodified verifier with UBSan trap\n'
    "$compiler" "${common_flags[@]}" "${ubsan_flags[@]}" "$source_file" -o "$build_dir/m83_verify_ubsan"
    check_lines "$build_dir/m83_verify_ubsan" "$build_dir/ubsan.log"

    printf 'Compiling unmodified verifier with -ftrapv\n'
    "$compiler" "${common_flags[@]}" -ftrapv "$source_file" -o "$build_dir/m83_verify_ftrapv"
    check_lines "$build_dir/m83_verify_ftrapv" "$build_dir/ftrapv.log"

    python3 replays/independent_spot_check.py
    printf 'PASS quick verification\n'
    exit 0
fi

if (( threads > 4 )); then
    cp "$source_file" "$build_dir/m83_verify_int128.cpp"
    (
        cd "$build_dir"
        patch --batch -p0 -o m83_verify_h4.cpp < "$package_dir/replays/h4_thread_cap.patch"
    )
    source_file="$build_dir/m83_verify_h4.cpp"
fi

"$compiler" "${common_flags[@]}" "${ubsan_flags[@]}" "$source_file" -o "$build_dir/m83_verify"
replay_log=$(mktemp "${TMPDIR:-/tmp}/ntl146-full.XXXXXXXX.log")
printf 'Full replay log: %s\n' "$replay_log"
"$build_dir/m83_verify" "$data_file" "$threads" 8 320 8192 \
    --schedule 320,640,960,1920,4096,8192 | tee "$replay_log"
python3 replays/independent_spot_check.py --compare-replay "$replay_log"
printf 'PASS full verification\n'
