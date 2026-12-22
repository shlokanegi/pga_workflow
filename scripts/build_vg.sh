#!/bin/bash
# Build vg at one commit and install it as <builds dir>/vg_<sha9>: a static binary that runs on any node, with
# vg_<sha9>.info recording what it was built from. The workflow never builds vg itself; it runs the binaries
# config.yaml names and checks each against its `commit`.
#
#   scripts/build_vg.sh <commit> [<pull request> | <fork>]
#   scripts/build_vg.sh 9dd45124a                  # a commit of vg master, or a release tag such as v1.78.0
#   scripts/build_vg.sh cafb4c5fd 5112             # a commit of vgteam/vg pull request 5112
#   scripts/build_vg.sh df076ef77 shlokanegi/vg    # a commit on a branch of the GitHub fork shlokanegi/vg
#
# Give the pull request for a commit that is only in an open pull request: its commits are fetched from
# vgteam/vg (refs/pull/<n>/head), whichever fork they were pushed from. A full 40-character commit is also fetched
# by itself, for one that a force-push has taken out of the pull request. The commit is built as given, never the
# pull request's newest one.
#
# VG_BUILDS  where builds go (required)
# VG_SRC     the checkout to build in [$VG_BUILDS/src]; cloned on first use
# JOBS       parallel compile jobs [16]
set -euo pipefail

[ $# -ge 1 ] || { sed -n '2,18p' "$0" | sed 's/^# \{0,1\}//' >&2; exit 1; }
commit=$1
pr=${2:-}
fork=""
if [[ $pr == */* ]]; then fork=$pr; pr=""; fi
# A commit or a release tag: a branch name could resolve to a stale branch of the checkout.
[[ $commit =~ ^[0-9a-f]{7,40}$ || $commit =~ ^v[0-9]+\.[0-9]+ ]] ||
    { echo "give a commit (7 to 40 hex characters) or a release tag such as v1.78.0, not '$commit'" >&2; exit 1; }
URL=https://github.com/vgteam/vg.git
[ -n "${VG_BUILDS:-}" ] || { echo "set VG_BUILDS to the folder builds go to" >&2; exit 1; }
SRC=${VG_SRC:-$VG_BUILDS/src}
JOBS=${JOBS:-16}

mkdir -p "$VG_BUILDS"
[ -d "$SRC/.git" ] || git clone "$URL" "$SRC"
cd "$SRC"
git fetch --quiet --tags "$URL" master
if [ -n "$pr" ]; then git fetch --quiet "$URL" "pull/$pr/head"; fi
if [ -n "$fork" ]; then git fetch --quiet "https://github.com/$fork.git" "+refs/heads/*:refs/remotes/forks/$fork/*"; fi
if [[ $commit =~ ^[0-9a-f]{40}$ ]]; then git fetch --quiet "$URL" "$commit" || true; fi

[[ $commit =~ ^v ]] && ref=refs/tags/$commit || ref=$commit
sha=$(git rev-parse --verify --quiet "${ref}^{commit}") || {
    echo "commit $commit not found in $SRC${pr:+ after fetching pull request $pr}${fork:+ after fetching $fork}; give the pull request or fork it is in" >&2
    exit 1
}
out="$VG_BUILDS/vg_${sha:0:9}"
if [ -x "$out" ]; then
    echo "$out already built"
    exit 0
fi

# The binary must be exactly the commit, so the checkout must have no changes of its own.
if [ -n "$(git status --porcelain --untracked-files=no --ignore-submodules=all)" ]; then
    echo "$SRC has local changes; remove them (or set VG_SRC to a clean checkout) first" >&2
    exit 1
fi
# Undo the previous build's sed below, so that the submodule update sees a clean sdsl-lite.
if [ -e deps/sdsl-lite/.git ]; then git -C deps/sdsl-lite checkout --quiet -- CMakeLists.txt; fi
git checkout --quiet --detach "$sha"
git submodule sync --quiet --recursive
git submodule update --init --recursive

# Include and library paths from the environment can put older copies of vg's own dependencies ahead of the
# ones in the checkout, and the static link then fails.
unset CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH LIBRARY_PATH
# A portable build, as vg's Dockerfile makes it: -march=native would tie the binary to the build host's CPU.
sed -i s/march=native/march=nehalem/ deps/sdsl-lite/CMakeLists.txt
export CFLAGS="-march=nehalem"
export CXXFLAGS="-march=nehalem -Wno-cast-user-defined"
nice -n 10 make -j"$JOBS" deps
# Some vg commits use std::unordered_map without including it, which GCC 15 rejects. Force-including the
# header leaves the source as committed.
export CXXFLAGS="$CXXFLAGS -include unordered_map"
nice -n 10 make -j"$JOBS" static
strip -d bin/vg

cp bin/vg "$out.partial"
mv "$out.partial" "$out"
{
    printf 'commit\t%s\n' "$sha"
    git log -1 --format=$'committed\t%cI%nsubject\t%s' "$sha"
    printf 'pull_request\t%s\n' "${pr:-none}"
    printf 'fork\t%s\n' "${fork:-none}"
    printf 'vg_version\t%s\n' "$("$out" version | sed -n 1p)"
    printf 'cxxflags\t%s\n' "$CXXFLAGS"
    printf 'built\t%s on %s\n' "$(date -Iseconds)" "$(hostname)"
} > "$out.info"
echo "installed $out"
