#!/usr/bin/env bash

set -Eeuo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"

load_config() {
    local config_path="${1:-${SCRIPT_DIR}/config.sh}"
    if [[ ! -r "${config_path}" ]]; then
        echo "ERROR: Configuration file is not readable: ${config_path}" >&2
        exit 1
    fi
    # shellcheck disable=SC1090
    source "${config_path}"
}

require_program() {
    local program="$1"
    if ! command -v "${program}" >/dev/null 2>&1; then
        echo "ERROR: Required program was not found in PATH: ${program}" >&2
        exit 1
    fi
}

require_file() {
    local path="$1"
    if [[ ! -s "${path}" ]]; then
        echo "ERROR: Required file is missing or empty: ${path}" >&2
        exit 1
    fi
}

absolute_path() {
    realpath -m -- "$1"
}

safe_mkdir() {
    mkdir -p -- "$1"
}

log() {
    printf '[%s] %s\n' "$(date --iso-8601=seconds)" "$*"
}
