#!/bin/bash
# Build vg at one commit of benedictpaten/read-likelihood-genotyping and install it as
# $DEST/vg_<sha9> (static, so it runs on any node), with vg_<sha9>.info recording its provenance.
#
#   scripts/build_vg.sh             # tip of the branch
#   scripts/build_vg.sh cd3c49f80   # any commit or ref
#
# <sha9> matches the g<sha> suffix vg writes into the anchors TSV's #vg-version line.
# Builds in its own checkout ($SRC), not ~/vg, so that one stays free to read and edit.
set -euo pipefail

# Where builds go: $VG_BUILDS, else config.yaml's vg_call.builds (the folder the workflow looks in).
DEST=${VG_BUILDS:-$(/usr/bin/env python3 -c 'import yaml; print(yaml.safe_load(open("config.yaml"))["vg_call"]["builds"])' 2>/dev/null)}
[ -n "$DEST" ] || { echo "set VG_BUILDS, or run from the workflow folder with vg_call.builds in config.yaml" >&2; exit 1; }
SRC=${VG_BUILD_SRC:-$DEST/src}
JOBS=${JOBS:-16}
REMOTE=benedictpaten
BRANCH=read-likelihood-genotyping
ref=${1:-$REMOTE/$BRANCH}

mkdir -p "$DEST"
if [ ! -d "$SRC/.git" ]; then
    git clone https://github.com/vgteam/vg.git "$SRC"
    git -C "$SRC" remote add "$REMOTE" https://github.com/benedictpaten/vg.git
fi
cd "$SRC"
git fetch --quiet --tags origin
git fetch --quiet "$REMOTE"

sha=$(git rev-parse --verify "${ref}^{commit}")
short=${sha:0:9}
out="$DEST/vg_$short"
if [ -x "$out" ]; then
    echo "$out already built"
    exit 0
fi

# Undo the previous build's sed below, so the submodule update sees a clean sdsl-lite.
if [ -e deps/sdsl-lite/.git ]; then git -C deps/sdsl-lite checkout --quiet -- CMakeLists.txt; fi
git checkout --quiet --detach "$sha"
git submodule sync --quiet --recursive
git submodule update --init --recursive

# Portable build, as vg's Dockerfile does it: this host is an AMD Opteron, and -march=native here
# would emit AMD-only instructions (XOP/FMA4/TBM) that crash on the compute nodes' CPUs.
sed -i s/march=native/march=nehalem/ deps/sdsl-lite/CMakeLists.txt
export CFLAGS="-march=nehalem"
PORTABLE="-march=nehalem -Wno-cast-user-defined"
CXXFLAGS="$PORTABLE" nice -n 10 make -j"$JOBS" deps
# src/linkage_model.hpp uses std::unordered_map without including it, which GCC 15 rejects.
# Force-including the header leaves the source exactly as committed; harmless once it is fixed.
export CXXFLAGS="$PORTABLE -include unordered_map"
nice -n 10 make -j"$JOBS" static
strip -d bin/vg

cp bin/vg "$out.partial"
mv "$out.partial" "$out"
{
    printf 'commit\t%s\n' "$sha"
    git log -1 --format=$'committed\t%cI%nsubject\t%s' "$sha"
    printf 'requested\t%s\n' "$ref"
    printf 'describe\t%s\n' "$(git describe --always --tags)"
    printf 'vg_version\t%s\n' "$("$out" version | head -1)"
    printf 'cxxflags\t%s\n' "$CXXFLAGS"
    printf 'built\t%s on %s\n' "$(date -Iseconds)" "$(hostname)"
} > "$out.info"
echo "installed $out"
