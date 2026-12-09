#!/usr/bin/env bash
# Download, build and install libsequence 1.8.9, the version CoMuStats needs.
#   bash install_libsequence.sh [prefix]          (default prefix: $HOME/local)
# Needs: a C++11 compiler, make, zlib (Debian/Ubuntu: zlib1g-dev), boost headers
# (libboost-dev). Builds with at most 8 parallel jobs.
set -e
PREFIX=${1:-$HOME/local}
VERSION=1.8.9
WORK=$(mktemp -d)
cd "$WORK"
curl -sL "https://github.com/molpopgen/libsequence/archive/refs/tags/$VERSION.tar.gz" | tar xz
cd "libsequence-$VERSION"
./configure --prefix="$PREFIX" > configure.log
# Modern compilers (gcc >= 11) no longer include <cmath>, <limits>, ... implicitly,
# and the 1.8.9 sources rely on that: include them explicitly.
make -j"$(( $(nproc) < 8 ? $(nproc) : 8 ))" \
     CXXFLAGS="-O2 -include cmath -include limits -include cstdint -include functional" > make.log
make install > install.log
echo "libsequence $VERSION installed in $PREFIX"
echo "Now compile CoMuStats with:  make LIBSEQ=$PREFIX"
rm -rf "$WORK"
