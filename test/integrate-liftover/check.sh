#!/usr/bin/env bash
# Без пути к готовому бинарнику собираем только то, что нужно выбранному режиму.
set -euo pipefail

root=$(cd "$(dirname "$0")/../.." && pwd)
targets=(all)

mode=--quick

if [[ ${1:-} == --full || ${1:-} == --external ]]; then
    mode=$1
    shift
    targets+=(test_lift lift_sam)
fi

if [[ $# == 0 ]]; then
    flags=(-s -j4 LEVIOSAM=1)
    case "$(uname -m)" in arm64|aarch64) flags+=(aarch64=1) ;; esac
    make -C "$root" "${flags[@]}" "${targets[@]}"
    set -- "$root/minimap2"
elif [[ $# != 1 || $1 == -* ]]; then
    echo "Usage: $0 [--full|--external] [MINIMAP2]" >&2
    exit 1
fi

exec python3 "$root/test/leviosam_smoke.py" "$mode" --minimap2 "$1"
