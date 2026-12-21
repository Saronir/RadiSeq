#!/usr/bin/env bash
# Reproduce the six pinned builds without checking out old revisions over local work.
set -euo pipefail
cd "$(dirname "$0")/../.."
root=$PWD
dest="$root/objects-native/stages"
mkdir -p "$dest"
tmp=$(mktemp -d "$dest/build.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
build() {
    local name=$1 ref=$2 variant=$3
    local dir="$tmp/$name"
    mkdir -p "$dir" "$dest/$name"
    git archive "$ref" source include Makefile.native | tar -x -C "$dir"
    echo "Building $name from $ref ($variant)"
    make -C "$dir" -f Makefile.native -j"${JOBS:-6}" PERF="$variant" CXX=g++ all
    mv "$dir/objects-native/$variant/RadiSeq" "$dest/$name/RadiSeq"
    printf '%s %s\n' "$ref" "$variant" > "$dest/$name/revision.txt"
}
# The first commit changes only the build system and log. Its source is
# identical to cfd7a2c3a839642b575427012d50453721ff1394.
phase1=ec38ca0c013c393e659dab824655b61e78589bbd
build base    "$phase1" portable
build native  "$phase1" native
build lto     "$phase1" lto
build encode  3ca6e142c1a56930da33068335330363e0f77e77 lto
build buffers 137c57dc2ff7ff5205a737d4a3a00feabfb2c723 lto
build ids     f21282c09ee8b4457afe4b7da7bffe23765ab47c lto
