#!/bin/bash

set -euo pipefail

cd "$(dirname "$0")"

# Check if a version number is provided
if [ "$#" -ne 1 ]; then
    echo "Usage: bash $0 <version_number>"
    exit 1
fi

# Version number from the first argument
VERSION=$1

# Directory for the release
RELEASE_DIR="../../releases"
VERSION_DIR="$RELEASE_DIR/polegon-$VERSION-alpha-linux-x86_64"

# Create version directory
rm -rf "$VERSION_DIR"
mkdir -p "$VERSION_DIR"

# Compile the program with optimizations and debugging information
g++ -std=c++17 -O3 -g -static -fopenmp *.cpp -o "$VERSION_DIR/polegon" 2> >(grep -v -e "gomp_target_init" -e "Using 'dlopen' in statically linked" >&2)

# Compile the debug version of the program
g++ -std=c++17 -g -static -fopenmp *.cpp -o "$VERSION_DIR/polegon_debug" 2> >(grep -v -e "gomp_target_init" -e "Using 'dlopen' in statically linked" >&2)

# Copy additional files
cp "$VERSION_DIR/polegon" polegon.tmp && mv -f polegon.tmp polegon
cp "$VERSION_DIR/polegon_debug" polegon_debug.tmp && mv -f polegon_debug.tmp polegon_debug
cp polegon_master "$VERSION_DIR/polegon_master"
cp ../../LICENSE "$VERSION_DIR/LICENSE"

# Change directory to releases
cd "$RELEASE_DIR"

# Create a tarball with the version number in the name
rm -f "polegon-$VERSION-alpha-linux-x86_64.tar.gz"
tar -czf "polegon-$VERSION-alpha-linux-x86_64.tar.gz" "polegon-$VERSION-alpha-linux-x86_64"
echo "wrote $(pwd)/polegon-$VERSION-alpha-linux-x86_64.tar.gz ($(du -h "polegon-$VERSION-alpha-linux-x86_64.tar.gz" | cut -f1))"
rm -rf "polegon-$VERSION-alpha-linux-x86_64" 
